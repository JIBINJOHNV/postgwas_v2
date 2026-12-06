"""Chromosome memory recovery waits for sibling results and executor exit."""

from contextlib import contextmanager
from concurrent.futures import Future, TimeoutError
from concurrent.futures.process import BrokenProcessPool
from errno import EAGAIN, ENOENT
from subprocess import CalledProcessError
from types import SimpleNamespace

import pytest

from postgwas.modules.harmonisation import service


@pytest.mark.parametrize("failure", [MemoryError("allocation failed"), BrokenProcessPool("worker lost"),
                                     OSError(EAGAIN, "cannot create worker"), CalledProcessError(137, "bcftools")])
@pytest.mark.parametrize("failure_at", [1, 2])
def test_round_drains_without_admitting_new_jobs(tmp_path, monkeypatch, failure, failure_at):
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
            if len(submitted) == failure_at:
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
    failed = submitted[failure_at - 1]
    assert result[failed]["resource_exhausted"] is True
    assert result[failed].get("memory_exhausted", False) is isinstance(failure, MemoryError)
    assert all(result[chrom]["status"] == "ok" for chrom in submitted if chrom != failed)
    assert result[next(chrom for chrom in chromosomes if chrom not in submitted)]["attempted"] is False


def test_slow_drain_warns_and_waits_for_pool_exit_before_returning(tmp_path, monkeypatch):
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
    result = service._run_one_round(
        pending=["1", "2", "3"], chr_file_by_chrom=dict.fromkeys(["1", "2", "3"], "input"),
        resource_maps={chrom: {} for chrom in ("1", "2", "3")}, round_no=1, attempts={},
        worker_kwargs={"threads": 1, "sample_column_dict": {}}, max_workers=2,
        sample_id="study", output_dir=tmp_path, output_layout={"chromosome_log": "{chromosome}.log"},
        screen_order="completion", logger=SimpleNamespace(error=lambda _: None, warn=events.append),
        memory_drain_timeout=1,
    )
    assert len(submitted) == 2
    assert events[0].startswith("Still waiting")
    assert events[1:] == ["pool exited"]
    assert result[submitted[0]]["resource_exhausted"] is True
    assert result[submitted[1]]["status"] == "ok"


def test_worker_resource_failure_survives_process_exception_serialization():
    import pickle

    from postgwas.modules.harmonisation.scheduling import (
        WorkerResourceFailure, is_worker_resource_failure, run_resource_checked_job,
    )

    def command(signum):
        raise RuntimeError("command failed") from CalledProcessError(signum, "bcftools")

    with pytest.raises(WorkerResourceFailure) as caught:
        run_resource_checked_job(command, -9)
    assert is_worker_resource_failure(pickle.loads(pickle.dumps(caught.value)))
    assert not is_worker_resource_failure(OSError(ENOENT, "input missing"))
    assert not is_worker_resource_failure(CalledProcessError(2, "bcftools"))


def test_worker_reduction_is_bounded_by_memory_and_retry_policy():
    cap = service._memory_retry_worker_cap
    assert cap(4, 1, 2, True) == 2
    assert cap(2, 2, 2, True) == 1
    assert cap(1, 3, 2, True) is None
    assert cap(4, 1, 0, True) is None
    assert cap(4, 1, 2, False) is None
