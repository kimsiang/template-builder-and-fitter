"""Standalone template calibration and pulse fitting in Python."""
from .templates import Template, load_template
from .core import FitResult, TemplateFitter
from .builder import PhaseProfile, TemplateBuild, TemplateBuilder
from .finder import FinderOptions, find_pulses
from .retry import retry_single
from .waveforms import Waveform, read_waveform, demo_trace
from .plotting import plot_fit

__version__ = "1.1.1"
__all__ = ["Template", "load_template", "FitResult", "TemplateFitter", "FinderOptions",
           "find_pulses", "retry_single", "Waveform", "read_waveform", "demo_trace", "plot_fit",
           "PhaseProfile", "TemplateBuild", "TemplateBuilder"]
