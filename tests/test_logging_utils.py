from __future__ import annotations

import logging

from zstarview import logging_utils
from zstarview.startup_log import BufferedStartupLogHandler


def test_setup_root_logger_can_skip_file_handler(monkeypatch) -> None:
    monkeypatch.setenv("ZSTARVIEW_DISABLE_FILE_LOGGING", "1")

    def fail_file_handler(*args, **kwargs):
        raise AssertionError("FileHandler should not be created when disabled")

    monkeypatch.setattr(logging, "FileHandler", fail_file_handler)

    root_logger = logging_utils.setup_root_logger()

    assert root_logger is logging.getLogger()


def _record(name: str) -> logging.LogRecord:
    return logging.LogRecord(name, logging.INFO, __file__, 1, "ready", None, None)


def test_display_formatter_omits_only_the_package_prefix() -> None:
    formatter = logging_utils.DisplayLogFormatter()
    record = _record("zstarview.cli.export_image")

    assert formatter.format(record).endswith(" [INFO] cli.export_image: ready")
    assert record.name == "zstarview.cli.export_image"
    for name in ("zstarview", "zstarview_other.mod", "urllib3.connectionpool"):
        assert formatter.format(_record(name)).endswith(f" [INFO] {name}: ready")


def test_console_is_short_and_log_file_keeps_full_names(
    monkeypatch, tmp_path, capsys
) -> None:
    monkeypatch.delenv("ZSTARVIEW_DISABLE_FILE_LOGGING", raising=False)
    monkeypatch.setattr(logging_utils, "LOG_PATH", str(tmp_path))
    root = logging.getLogger()
    monkeypatch.setattr(root, "handlers", [])
    level = root.level
    try:
        logging_utils.setup_root_logger()
        logging.getLogger("zstarview.gui.window").warning("hello")
    finally:
        for handler in root.handlers:
            if isinstance(handler, logging.FileHandler):
                handler.close()
        root.setLevel(level)

    assert "[WARNING] gui.window: hello" in capsys.readouterr().err
    assert "[WARNING] zstarview.gui.window: hello" in (tmp_path / "app.log").read_text(
        encoding="utf-8"
    )


def test_startup_log_window_lines_omit_package_prefix() -> None:
    lines: list[str] = []
    handler = BufferedStartupLogHandler()
    handler.set_consumer(lambda line, _level: lines.append(line))
    handler.emit(_record("zstarview.gui.viewer"))

    assert len(lines) == 1
    assert lines[0].endswith(" [INFO] gui.viewer: ready")
