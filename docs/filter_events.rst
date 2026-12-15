.. _filter_events:

Keeping events of some types: sst1mpipe-filter-events
=====================================================

``sst1mpipe-filter-events`` reads a file (SST-1M zfits, simtel or ctapipe HDF5), keeps only the
events whose ``event.trigger.event_type`` (:class:`ctapipe.containers.EventType`, see
:ref:`camera_event_type`) is one of the chosen types, and writes them in a ctapipe HDF5 file with the
ctapipe :class:`~ctapipe.io.DataWriter`. The R0 waveforms are written by default.

Usage
-----

``--event-type`` (``-t``) takes an ``EventType`` name. Repeat it to keep several types.

.. code-block:: bash

    # sky pedestal events of an observation run
    sst1mpipe-filter-events -i SST1M1_20260120_1179.fits.fz -o SST1M1_20260120_1179.pedestal.h5 \
        --event-type SKY_PEDESTAL

    # pedestal events of a dark run
    sst1mpipe-filter-events -i SST1M2_20260119_0007.fits.fz -o SST1M2_20260119_0007.dark.h5 \
        --event-type DARK_PEDESTAL

    # several types
    sst1mpipe-filter-events -i run.fits.fz -o run.h5 --event-type SKY_PEDESTAL --event-type SUBARRAY

Options:

- ``-i`` / ``--input``: input file.
- ``-o`` / ``--output``: output HDF5 file. The name is the user's: the tool adds no extension.
- ``-t`` / ``--event-type``: event type to keep, repeatable (e.g. ``SKY_PEDESTAL``, ``DARK_PEDESTAL``, ``SUBARRAY``).
- ``-m`` / ``--max-events``: maximum number of events read.
- ``--progress``: show a progress bar.
- ``--overwrite``: replace an existing output file.
- ``--DataWriter.write_r0_waveforms=False``, ``--DataWriter.write_r1_waveforms=True``, ...: data levels written.

The types can also be given in a config file (``--config``):

.. code-block:: yaml

    FilterEventsTool:
      event_types: [SKY_PEDESTAL, DARK_PEDESTAL]

Reading the output
------------------

.. code-block:: python

    from ctapipe.io import read_table

    waveforms = read_table("SST1M1_20260120_1179.pedestal.h5", "/r0/event/telescope/tel_021")
    triggers = read_table("SST1M1_20260120_1179.pedestal.h5", "/dl1/event/telescope/trigger")
