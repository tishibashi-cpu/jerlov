"""Opt-in outer parallelism. Keep all reductions in input order."""
from __future__ import annotations

from collections import deque
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from itertools import islice
import multiprocessing
import os

from . import _backend


def _workers():
    raw = os.environ.get("JERLOV_WORKERS", "1")
    if not raw.isascii() or not raw.isdecimal() or not 1 <= int(raw) <= 32:
        raise ValueError("JERLOV_WORKERS must be an integer from 1 to 32")
    return int(raw)


workers = _workers()


def ordered(fn, jobs, *, processes=False):
    """Limit outstanding work and return values in serial order."""
    count = min(workers, len(jobs)) if _backend.native is not None else 1
    if count < 2:
        yield from map(fn, jobs)
        return
    if processes:
        pool = ProcessPoolExecutor(
            max_workers=count, mp_context=multiprocessing.get_context("spawn"))
    else:
        pool = ThreadPoolExecutor(max_workers=count)
    with pool:
        todo = iter(jobs)
        pending = deque(pool.submit(fn, job)
                        for job in islice(todo, count * 2))
        try:
            while pending:
                result = pending.popleft().result()
                for job in todo:
                    pending.append(pool.submit(fn, job))
                    break
                yield result
        finally:
            for task in pending:
                task.cancel()
