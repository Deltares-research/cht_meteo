"""Tests for download progress reporting, warnings and cancelling (no network)."""

import datetime

import pytest

from cht_meteo import DownloadCancelled, MeteoDataset


class _FakeAnalysis(MeteoDataset):
    """Analysis source that reports progress and one warning, without downloading."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.source_type = "analysis"
        self.source_time_interval = 3

    def download_analysis_times(self, requested_times, **kwargs):
        n = len(requested_times)
        for i, _ in enumerate(requested_times):
            self.report_progress(i, n, f"step {i + 1} of {n}")
            if i == 1:
                self.report_warning("server returned 503")
        self.report_progress(n, n, "done")


T0 = datetime.datetime(2020, 1, 1)
T1 = T0 + datetime.timedelta(hours=12)  # 5 analysis times


def test_progress_and_warnings(tmp_path):
    calls = []
    md = _FakeAnalysis(name="fake", path=str(tmp_path))
    md.download([T0, T1], progress=lambda *a: calls.append(a) or True)
    assert calls[0] == (0, 5, "step 1 of 5", None)
    assert calls[2] == (1, 5, "step 2 of 5", "server returned 503")  # warning call
    assert calls[-1] == (5, 5, "done", "server returned 503")
    assert md.download_warnings == ["server returned 503"]


def test_cancel(tmp_path):
    md = _FakeAnalysis(name="fake", path=str(tmp_path))
    with pytest.raises(DownloadCancelled):
        md.download([T0, T1], progress=lambda done, total, text, warning: done < 2)
    # The callback is released after a cancelled download
    assert md._progress is None
    md.download([T0, T1])  # no callback: runs to the end
