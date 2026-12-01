"""
Merge of DL1 / DL2 files of sst1mpipe (tool sst1mpipe-merge): the ctapipe MergeTool (ctapipe-merge),
with an offset of the obs_ids of each input file.

All the options of ctapipe-merge are available (``--input-dir``, ``--pattern``, ``--no-dl1-images``,
``--skip-broken-files``, ...). In addition, ``--obs-id-offset`` gives one offset per input file, added
to the obs_ids of all its tables (observation blocks, simulation runs, shower distributions, events)
before the merge, in a temporary copy of the file (the input files are not modified). The simulations
of several zenith angles have the same CORSIKA runs (obs_ids), which ctapipe-merge cannot merge: with
an offset per zenith angle (e.g. zenith * 10000000), they can be merged into one training file.

Usage::

    sst1mpipe-merge --input-dir dl1/ --pattern "gamma_diffuse_*.dl1.h5" --output gamma_diffuse.dl1.h5

    sst1mpipe-merge ze20/proton_train.dl1.h5 ze40/proton_train.dl1.h5 \\
        --obs-id-offset 200000000 --obs-id-offset 400000000 --output proton_train.dl1.h5
"""
import shutil
import tempfile
from pathlib import Path

import numpy as np
import tables
from ctapipe.core import ToolConfigurationError
from ctapipe.core.traits import List, Int
from ctapipe.tools.merge import MergeTool

__all__ = ["SST1MMergeTool", "offset_obs_ids", "main"]


def offset_obs_ids(path, offset):
    """
    Add ``offset`` to the column ``obs_id`` of all the tables of the HDF5 file ``path``, in place.

    Returns
    -------
    int
        Number of modified tables.
    """
    n_tables = 0
    with tables.open_file(path, mode="a") as h5file:
        for table in h5file.walk_nodes("/", classname="Table"):
            if "obs_id" not in table.colnames or table.nrows == 0:
                continue
            obs_ids = table.col("obs_id")
            if int(obs_ids.max()) + offset > np.iinfo(obs_ids.dtype).max:
                raise OverflowError(
                    f"{table._v_pathname}: obs_id + {offset} does not fit in {obs_ids.dtype}"
                )
            table.modify_column(colname="obs_id", column=obs_ids + obs_ids.dtype.type(offset))
            n_tables += 1
    return n_tables


class SST1MMergeTool(MergeTool):
    """ctapipe-merge with an offset of the obs_ids of each input file (``--obs-id-offset``)"""

    name = "sst1mpipe-merge"
    description = __doc__
    examples = """
    sst1mpipe-merge --input-dir dl1/ --pattern "*.dl1.h5" --output merged.dl1.h5
    sst1mpipe-merge a.dl1.h5 b.dl1.h5 --obs-id-offset 0 --obs-id-offset 10000000 --output ab.dl1.h5
    """

    obs_id_offsets = List(
        Int(),
        default_value=[],
        help=(
            "Offset added to the obs_ids of each input file (one per input file, in the order of the"
            " input files), in a temporary copy of the file. Empty: no offset."
        ),
    ).tag(config=True)

    aliases = {**MergeTool.aliases, "obs-id-offset": "SST1MMergeTool.obs_id_offsets"}

    def setup(self):
        super().setup()
        self._tmp_dir = None
        if not self.obs_id_offsets:
            return
        if len(self.obs_id_offsets) != len(self.input_files):
            raise ToolConfigurationError(
                f"{len(self.obs_id_offsets)} obs_id offsets for {len(self.input_files)} input files"
            )
        self._tmp_dir = tempfile.TemporaryDirectory(
            prefix="sst1mpipe-merge-", dir=Path(self.merger.output_path).parent
        )
        copies = []
        for i, (path, offset) in enumerate(zip(self.input_files, self.obs_id_offsets, strict=True)):
            copy = Path(self._tmp_dir.name) / f"{i}_{Path(path).name}"
            shutil.copy(path, copy)
            n_tables = offset_obs_ids(copy, offset)
            self.log.info("%s: obs_id + %d in %d tables", path, offset, n_tables)
            copies.append(copy)
        self.input_files = copies

    def finish(self):
        try:
            super().finish()
        finally:
            if self._tmp_dir is not None:
                self._tmp_dir.cleanup()


def main():
    SST1MMergeTool().run()


if __name__ == "__main__":
    main()
