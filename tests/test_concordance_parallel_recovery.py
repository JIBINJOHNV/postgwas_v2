"""Resource-aware concordance fan-out preserves completed work on retry."""

from concurrent.futures import Future
from contextlib import contextmanager
from errno import EAGAIN
from types import SimpleNamespace

import polars as pl
import pytest

from postgwas.modules.harmonisation.concordance import service
from postgwas.modules.harmonisation.policies import default_policies


def test_concordance_uses_cpu_and_memory_limits(tmp_path):
    path = tmp_path / "input.parquet"
    pl.DataFrame({service.PARTITION_COLUMN: ["1", "2", "3", "4"]}).write_parquet(path)
    workers, threads, available, reservations = service._concordance_worker_budget(
        ["1", "2", "3", "4"], (path,), 4, 8, default_policies(), external_template=False,
    )
    assert workers == 3
    assert set(reservations) == set("1234")
    assert workers * threads <= 4
    assert 0 < available < 8


@pytest.mark.parametrize("fail_at_one", [False, True])
@pytest.mark.parametrize("failure", [MemoryError("exhausted"), OSError(EAGAIN, "worker unavailable")])
def test_recovery_drains_and_reuses_successful_partitions(tmp_path, monkeypatch, fail_at_one, failure):
    pools = []
    submitted = []
    active = False

    @contextmanager
    def executor(workers, threads):
        nonlocal active
        assert not active
        active = True
        pools.append(workers)

        class Pool:
            def submit(self, _resource_wrapper, _worker, chromosome, *_args):
                submitted.append((workers, chromosome))
                future = Future()
                if chromosome == "1" and (workers > 1 or fail_at_one):
                    future.set_exception(failure)
                else:
                    future.set_result(({"partition": chromosome}, {}, {}, []))
                return future

        try:
            yield Pool()
        finally:
            active = False

    messages = []
    log = SimpleNamespace(info=messages.append, warning=messages.append)
    monkeypatch.setattr(service, "bounded_polars_executor", executor)
    partitions = list("12345678")
    args = (partitions, None, tmp_path, 4, 2, 8, default_policies(), log, dict.fromkeys(partitions, 1.0))
    if fail_at_one:
        with pytest.raises(service.ConcordanceValidationError, match="No further lower-concurrency"):
            service._parallel_partitions(*args)
    else:
        result = service._parallel_partitions(*args)
        assert set(result) == set(partitions)
    assert pools == [4, 2, 1]
    assert submitted[0] == (4, "1")
    assert all(chromosome in "5678" for _, chromosome in submitted[1:4])
    submitted_chromosomes = [chromosome for _, chromosome in submitted]
    assert submitted_chromosomes.count("2") == (0 if fail_at_one else 1)
    assert submitted_chromosomes.count("5") == submitted_chromosomes.count("6") == 1
    assert any("8.00 GiB per slot" in line for line in messages)
