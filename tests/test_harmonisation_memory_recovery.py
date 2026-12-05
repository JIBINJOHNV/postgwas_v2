"""Chromosome memory recovery waits for sibling results and executor exit."""

from contextlib import contextmanager
from concurrent.futures import Future, TimeoutError
from concurrent.futures.process import BrokenProcessPool

import pytest

from postgwas.modules.harmonisation import service


@pytest.mark.parametrize("failure", [MemoryError("allocation failed"), BrokenProcessPool("worker lost")])
def test_round_drains_without_admitting_new_jobs(tmp_path, monkeypatch, failure):
    submitted = []
    settled = []
    events = []

    class Executor:
        def submit(self, _fn, **kwargs):
            chromosome = kwargs["chromosome"]
            submitted.append(chromosome)

            class Completed(Future):
                def result(self):
                    settled.append(chromosome)
                    return super().result()

            future = Completed()
            if len(submitted) == 1:
                future.set_exception(failure)
            else:
                future.set_result((chromosome, {}, "", "ok"))
            return future

    @contextmanager
    def executor(*_args):
        yield Executor()
        events.append("pool exited")

    monkeypatch.setattr(service, "_bounded_chromosome_executor", executor)
    monkeypatch.setattr(service, "as_completed", lambda futures, **kwargs: iter(futures))
    monkeypatch.setattr(service, "print_chromosome_summary", lambda **kwargs: None)
    chromosomes = ["1", "2", "3", "4", "5"]
    result = service._run_one_round(
        pending=chromosomes, chr_file_by_chrom=dict.fromkeys(chromosomes, "input"),
        resource_maps={chrom: {} for chrom in chromosomes}, round_no=1, attempts={},
        worker_kwargs={"threads": 1, "sample_column_dict": {}}, max_workers=4,
        sample_id="study", output_dir=tmp_path, output_layout={"chromosome_log": "{chromosome}.log"},
        screen_order="completion", logger=None, memory_drain_timeout=60,
    )
    assert len(submitted) == 4
    assert settled == submitted
    assert events == ["pool exited"]
    assert result[submitted[0]].get("memory_exhausted", False) is isinstance(failure, MemoryError)
    assert all(result[chrom]["status"] == "ok" for chrom in submitted[1:])
    assert result[next(chrom for chrom in chromosomes if chrom not in submitted)]["attempted"] is False


def test_expired_drain_waits_for_pool_exit_before_raising(tmp_path, monkeypatch):
    submitted = []
    events = []

    class Executor:
        def submit(self, _fn, **kwargs):
            chromosome = kwargs["chromosome"]
            submitted.append(chromosome)
            future = Future()
            if len(submitted) == 1:
                future.set_exception(MemoryError("allocation failed"))
            else:
                future.set_result((chromosome, {}, "", "ok"))
            return future

    @contextmanager
    def executor(*_args):
        yield Executor()
        events.append("pool exited")

    def ordered(futures, timeout=None):
        if timeout is not None:
            raise TimeoutError
        return iter(futures)

    monkeypatch.setattr(service, "_bounded_chromosome_executor", executor)
    monkeypatch.setattr(service, "as_completed", ordered)
    monkeypatch.setattr(service, "print_chromosome_summary", lambda **kwargs: None)
    with pytest.raises(MemoryError, match="drain exceeded"):
        service._run_one_round(
            pending=["1", "2", "3"], chr_file_by_chrom=dict.fromkeys(["1", "2", "3"], "input"),
            resource_maps={chrom: {} for chrom in ("1", "2", "3")}, round_no=1, attempts={},
            worker_kwargs={"threads": 1, "sample_column_dict": {}}, max_workers=2,
            sample_id="study", output_dir=tmp_path, output_layout={"chromosome_log": "{chromosome}.log"},
            screen_order="completion", logger=None, memory_drain_timeout=1,
        )
    assert len(submitted) == 2
    assert events == ["pool exited"]


def test_worker_reduction_is_bounded_by_memory_and_retry_policy():
    cap = service._memory_retry_worker_cap
    assert cap(4, 1, 2, True) == 2
    assert cap(2, 2, 2, True) == 1
    assert cap(1, 3, 2, True) is None
    assert cap(4, 1, 0, True) is None
    assert cap(4, 1, 2, False) is None
