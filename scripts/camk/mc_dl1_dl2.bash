#!/bin/bash

################################
#  DL1 -> DL2 of simulations   #
################################
# Test files (point gammas, diffuse gammas, protons) of each zenith angle of MC_ZENITHS, with the
# models of models/<MODELS_NAME>, in three versions: dl2/<MODELS_NAME>/ze<zenith>/<version>/
# - stereo: the stereo models (models/<MODELS_NAME>/stereo): the events with both telescopes, combined
# - tel1, tel2: the mono models (models/<MODELS_NAME>/mono), one telescope alone (its mono reconstruction)
# Task 9 i + 3 j + k: zenith angle i, version j, file k.
# The stereo direction is the combiner of the stereo models (sst1mpipe_train_stereo.yaml: StereoDispSignClosestCombiner, SST-1M Crab paper).
# The random forests use the CPUs of the task (--n-jobs): MC_DL2_CPUS (submit_mc.bash, default 16).

#SBATCH --job-name=mc-dl1-dl2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=0-08:00:00
#SBATCH --qos=long
#SBATCH --partition=pctacamk
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=3G

source "${SST1MPIPE_ROOT:-${SLURM_SUBMIT_DIR:-.}}/scripts/camk/common.bash"

read -ra ZENITHS <<< "${MC_ZENITHS}"
NAMES=(gamma_point gamma_diffuse_test proton_test)
VERSIONS=(stereo tel1 tel2)
TASK=${SLURM_ARRAY_TASK_ID:-0}
ZENITH=${ZENITHS[TASK / 9]}
VERSION=${VERSIONS[TASK % 9 / 3]}
NAME=${NAMES[TASK % 3]}
# telescopes of the models
case "${VERSION}" in
  tel1) TELESCOPES="[1]" ;;
  tel2) TELESCOPES="[2]" ;;
  stereo) TELESCOPES="[]" ;;
esac
OUTPUT="${MC_DIRECTORY}/dl2/${MODELS_NAME}/ze${ZENITH}/${VERSION}/${NAME}.dl2.h5"
mkdir -p "$(dirname "${OUTPUT}")"
SET=mono
[[ "${VERSION}" == stereo ]] && SET=stereo
mapfile -t MODELS < <(models_args "${MC_DIRECTORY}/models/${MODELS_NAME}/${SET}")
(( ${#MODELS[@]} > 0 )) || exit 1
sst1mpipe-apply-models -i "${MC_DIRECTORY}/merged/ze${ZENITH}/${NAME}.dl1.h5" "${MODELS[@]}" -o "${OUTPUT}" \
  --ApplyModels.telescopes="${TELESCOPES}" --n-jobs "${SLURM_CPUS_PER_TASK:-1}" --overwrite --no-progress
