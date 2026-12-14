"""Allocate axons on synthetic fibers with a custom JSON settings file.

Run from this folder. ``make_fibers.py`` writes the fibers first.
"""

import logging

import ossdbs
from ossdbs.axon_processing import AxonModels

ossdbs.set_logger(level=logging.INFO)

# the stimulation folder and hemisphere are only used for Lead-DBS settings
axon_models = AxonModels(".", 0, "allocation.json")
axon_models.convert_fibers_to_axons()
