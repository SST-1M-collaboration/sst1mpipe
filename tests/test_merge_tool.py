"""Tests of sst1mpipe-merge (SST1MMergeTool)"""
import numpy as np
import pytest
from ctapipe.containers import SubarrayDL0Container, SubarrayEventContainer, ObservationBlockContainer, SchedulingBlockContainer
from ctapipe.core import Provenance, ToolConfigurationError, run_tool
from ctapipe.instrument import SubarrayDescription
from ctapipe.io import DataWriter, read_table
from importlib.resources import files

from sst1mpipe.scripts.sst1mpipe_merge_tool import SST1MMergeTool, offset_obs_ids


class _Source:
    """Minimal event source for the DataWriter"""

    is_simulation = False
    simulation_config = {}
    datalevels = ()

    def __init__(self, subarray, obs_id):
        self.subarray = subarray
        self.obs_ids = [obs_id]
        self.observation_blocks = {obs_id: ObservationBlockContainer(obs_id=np.uint64(obs_id), sb_id=np.uint64(obs_id))}
        self.scheduling_blocks = {obs_id: SchedulingBlockContainer(sb_id=np.uint64(obs_id))}


def _write(path, obs_id, n_events=3):
    subarray = SubarrayDescription.from_hdf(
        files("sst1mpipe") / "resources/instrument/sst1m_array.h5"
    )
    Provenance().start_activity("test-write")
    with DataWriter(event_source=_Source(subarray, obs_id), output_path=path) as writer:
        for event_id in range(n_events):
            event = SubarrayEventContainer()
            event.index.obs_id = obs_id
            event.index.event_id = event_id
            event.dl0 = SubarrayDL0Container()
            writer(event)
    Provenance().finish_activity()


@pytest.fixture
def same_obs_id_files(tmp_path):
    paths = [tmp_path / "a.h5", tmp_path / "b.h5"]
    for path in paths:
        _write(path, obs_id=1)
    return paths


def test_offset_obs_ids(tmp_path):
    path = tmp_path / "a.h5"
    _write(path, obs_id=1)
    assert offset_obs_ids(path, 100) > 0
    assert np.all(read_table(path, "/configuration/observation/observation_block")["obs_id"] == 101)


def test_merge_with_offsets(same_obs_id_files, tmp_path):
    output = tmp_path / "merged.h5"
    ret = run_tool(
        SST1MMergeTool(),
        [*map(str, same_obs_id_files), f"--output={output}",
         "--obs-id-offset=0", "--obs-id-offset=10000000"],
        raises=True,
    )
    assert ret == 0
    obs_ids = read_table(output, "/configuration/observation/observation_block")["obs_id"]
    assert sorted(set(obs_ids)) == [1, 10000001]
    # inputs untouched, no temporary files left
    assert np.all(read_table(same_obs_id_files[1], "/configuration/observation/observation_block")["obs_id"] == 1)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["a.h5", "b.h5", "merged.h5"]


def test_merge_wrong_number_of_offsets(same_obs_id_files, tmp_path):
    with pytest.raises(ToolConfigurationError):
        run_tool(
            SST1MMergeTool(),
            [*map(str, same_obs_id_files), f"--output={tmp_path / 'm.h5'}", "--obs-id-offset=1"],
            raises=True,
        )
