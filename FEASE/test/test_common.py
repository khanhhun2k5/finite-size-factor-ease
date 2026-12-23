import pytest

from fease import common


def square(value):
    return value * value


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    monkeypatch.setattr(common, "CHECKPOINTS", tmp_path)


def test_resume_with_other_worker_count_keeps_results():
    tasks = [(value,) for value in range(40)]
    expected = [value * value for value in range(40)]
    assert common.run_parallel(square, tasks, 1) == expected
    sorted(common.checkpoint_folder(square, tasks).glob("*.pkl"))[1].unlink()
    assert common.run_parallel(square, tasks, 2) == expected


def test_damaged_checkpoint_is_rejected():
    tasks = [(value,) for value in range(40)]
    common.run_parallel(square, tasks, 1)
    parts = sorted(common.checkpoint_folder(square, tasks).glob("*.pkl"))
    parts[0].write_bytes(parts[1].read_bytes()[:0] + b"\x80\x04]\x94.")
    with pytest.raises(RuntimeError):
        common.run_parallel(square, tasks, 1)
