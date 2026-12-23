import copy
import logging
import os
import sys
from pathlib import Path

from .paths import LOG_PATH

logger = logging.getLogger(__name__)

LOG_FORMAT = "%(asctime)s [%(levelname)s] %(name)s: %(message)s"
_PACKAGE_LOGGER_PREFIX = "zstarview."


class DisplayLogFormatter(logging.Formatter):
    """Format on-screen log lines without the package prefix in logger names."""

    def __init__(self) -> None:
        super().__init__(LOG_FORMAT)

    def format(self, record: logging.LogRecord) -> str:
        if record.name.startswith(_PACKAGE_LOGGER_PREFIX):
            # Other handlers share the record, so change a copy only.
            record = copy.copy(record)
            record.name = record.name.removeprefix(_PACKAGE_LOGGER_PREFIX)
        return super().format(record)


def _resolve_log_level() -> int:
    raw = os.getenv("LOG_LEVEL", "").strip()
    if not raw:
        return int(logging.INFO)
    if raw.isdigit():
        return int(raw)
    level = logging.getLevelName(raw.upper())
    if isinstance(level, int):
        return int(level)
    return int(logging.INFO)


def _should_disable_file_logging() -> bool:
    raw = os.getenv("ZSTARVIEW_DISABLE_FILE_LOGGING", "").strip().lower()
    return raw in {"1", "true", "yes", "on"}


def setup_root_logger() -> logging.Logger:
    """Configure and return the root logger for the application."""
    log_level = _resolve_log_level()
    console_handler = logging.StreamHandler(sys.stderr)
    console_handler.setFormatter(DisplayLogFormatter())
    logging.basicConfig(level=log_level, handlers=[console_handler])
    root_logger = logging.getLogger()
    root_logger.setLevel(log_level)

    if _should_disable_file_logging():
        return root_logger

    log_dir = Path(LOG_PATH)
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / "app.log"

    try:
        file_handler = logging.FileHandler(log_path, encoding="utf-8")
    except OSError as exc:
        logger.warning("Failed to open log file %s: %s", log_path, exc)
        return root_logger

    file_handler.setLevel(log_level)
    # The log file keeps full logger names for searching and diagnosis.
    file_handler.setFormatter(logging.Formatter(LOG_FORMAT))
    root_logger.addHandler(file_handler)

    logger.info("Logging to file: %s", log_path)
    return root_logger
