
import pytest

import wrapper as wrapper_module


class FakeLogger:
    def info(self, message):
        print(f"INFO: {message}")

    def warning(self, message):
        print(f"WARNING: {message}")

    def error(self, message):
        print(f"ERROR: {message}")


class FakeThread:
    def start(self):
        pass

    def join(self):
        pass


@pytest.mark.parametrize(
    "tumorsample, normalsample",
    [
        ("55796277", None),
        ("55796277", "55796278X"),
        ("55796278X", None),
    ],
    ids=[
        "tumor-only-55796277",
        "paired-55796277-55796278X",
        "tumor-only-55796278X",
    ],
)


def test_runtags(tmp_path, monkeypatch, tumorsample, normalsample):
    """Test manual run emails using real SLIMS data."""
    print()
    def fake_submit_pipeline(
        tumorsample, normalsample, gender, outpath,
        config, logger, threads, send_email, qc_stop
    ):
        outputdir = tmp_path / "output"
        outputdir.mkdir()

        (outputdir / "workflow_finished.txt").touch()

        threads.append(FakeThread())
        return str(outputdir)

    monkeypatch.setattr(
        wrapper_module, "submit_pipeline", fake_submit_pipeline
    )

    monkeypatch.setattr(
        wrapper_module, "setup_logger", lambda *args: FakeLogger()
    )

    # Run the actual manual wrapper.
    wrapper_module.manual(
        tumorsample=tumorsample,
        normalsample=normalsample,
        outpath=str(tmp_path),
        send_email=True,
        qcsummary=True
    )

