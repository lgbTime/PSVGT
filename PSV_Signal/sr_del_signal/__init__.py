"""SR-DEL signal Python module for short-read deletion calling."""
from .model import DeletionResult, DeletionSignal
from .runner import call_deletions

__all__ = ["DeletionSignal", "DeletionResult", "call_deletions"]
__version__ = "0.2.0"
