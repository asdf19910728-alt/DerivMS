import logging
from logging.handlers import RotatingFileHandler
from derivms.config import ROOT, load_settings


def configure_logging():
    logger = logging.getLogger("derivms")
    if not logger.handlers:
        directory = ROOT / load_settings().log_directory
        directory.mkdir(parents=True, exist_ok=True)
        handler = RotatingFileHandler(directory / "derivms.log", maxBytes=2_000_000,
                                      backupCount=3, encoding="utf-8")
        handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
        logger.addHandler(handler)
        logger.setLevel(logging.INFO)
    # Never log request payloads, molecular libraries, API keys or headers.
    return logger

