.. _camk_simulations:

Models and IRFs from simulations on camk
========================================

The scripts of ``scripts/camk`` train the models and compute the IRFs from the simulations on the
camk cluster (SLURM): R0 -> DL1 -> merge -> training -> DL2 -> IRFs. The data of a night (R0 -> DL3)
are processed by the scripts of ``scripts/daily``, see :ref:`data_processing`.

.. code-block:: bash

   bash scripts/camk/submit_mc.bash

The submit script runs on the login node and submits the jobs with their dependencies. Paths and
settings are in ``scripts/camk/sst1mpipe.env`` (default simulations:
``/work/se3/jurysek/sst1m_crab_paper_mc``, ``<particle>/zenith_<zenith>deg/``); every variable can be
set in the environment instead. The logs of the jobs are written next to the outputs, in
``$MC_LOGS`` (default ``$MC_DIRECTORY/logs``).

Steps
-----

.. list-table::
   :widths: 25 75

   * - ``mc_r0_dl1.bash``
     - ``sst1mpipe-process``, ``MC_FILES_PER_TASK`` simtel files per array task, per particle and
       zenith angle (``MC_ZENITHS``)
   * - ``mc_merge.bash``
     - ``sst1mpipe-merge``, one array task per merged file (5 per zenith angle): training
       (``MC_TRAIN_FRACTION``) and test files of each zenith angle in ``merged/ze<z>/``
   * - ``mc_merge_train.bash``
     - with several training zenith angles (``MC_TRAIN_ZENITHS``): their training files in
       ``merged/train_<MODELS_NAME>/``, one array task per particle
   * - ``mc_train.bash``
     - ``sst1mpipe-train-*``: energy, particle classifier and disp models in
       ``models/<MODELS_NAME>/mono/`` (image parameters) and ``models/<MODELS_NAME>/stereo/`` (image
       parameters and the impact distance and ``h_max`` of the HillasReconstructor, events with both
       telescopes), with plots
   * - ``mc_dl1_dl2.bash``
     - ``sst1mpipe-apply-models`` on the test files of each zenith angle:
       ``dl2/<MODELS_NAME>/ze<z>/stereo`` (stereo models, events with both telescopes, direction
       combined by ``StereoDispSignClosestCombiner`` as in the SST-1M Crab paper), ``tel1``, ``tel2``
       (mono models, one telescope alone); the random forests use the ``MC_DL2_CPUS`` CPUs of each task
       (default 16, ``--n-jobs``)
   * - ``mc_irf.bash``
     - ``sst1mpipe-optimize-event-selection``, ``sst1mpipe-compute-irf`` (ctapipe IRF tools with the
       Crab Nebula spectrum of MAGIC and protons + helium of the paper): point-like and full enclosure
       IRFs per zenith angle and mode (``tel1``, ``tel2``, ``stereo``), in
       ``irf/<MODELS_NAME>/<IRF_CUTS>/<mode>/ze<z>/``, with their figures (``plots/``,
       ``sst1mpipe-plot-irfs``)
   * - ``mc_irf_comparison.bash``
     - figures of the three modes together, with the Crab paper as dashed lines, in
       ``irf/<MODELS_NAME>/<IRF_CUTS>/comparison/ze<z>/``

Starting from a later step: ``MC_START``
----------------------------------------

``MC_START`` is the first step submitted: ``dl1`` (default, everything), ``merge``, ``train``, ``dl2``
or ``irf``. The steps before it are not run: their outputs must already be in ``MC_DIRECTORY`` from a
previous submission with the same settings (``MC_ZENITHS``, ``MC_TRAIN_ZENITHS``). For example, the
IRFs again with the optimized cuts, from the DL2 already there:

.. code-block:: bash

   MC_START=irf IRF_CUTS=optimized bash scripts/camk/submit_mc.bash

Several zenith angles
---------------------

``MODELS_NAME`` is made of the zenith angles of the training, ``ze20`` or ``ze20_30``
(``MC_TRAIN_ZENITHS``, default ``MC_ZENITHS``): the models, DL2 and IRFs of different trainings do
not overwrite each other. E.g. a new zenith angle (ze30) and models trained on ze20 and ze30, the files
of ze20 being already merged:

.. code-block:: bash

   MC_ZENITHS="30" MC_TRAIN_ZENITHS="20 30" bash scripts/camk/submit_mc.bash

and then the DL2 and IRFs of ze20 with these models:
``MC_START=dl2 MC_ZENITHS="20" MC_TRAIN_ZENITHS="20 30"``. The simulations of the zenith angles have
the same CORSIKA runs (obs_id): in the training files of several zenith angles, the obs_ids of each
zenith angle are shifted by zenith × 10000000 (``sst1mpipe-merge --obs-id-offset``).

IRF cuts
--------

``IRF_CUTS=paper`` (default: fixed cuts of arXiv:2506.01733, 60 % gamma efficiency per energy bin and
one theta cut of 80 % containment) or ``optimized`` (best sensitivity). The background is weighted to
protons + helium (``IRF_BACKGROUND=p_he``, or ``protons``).

Comparison with the published performance (``ref:``: IRF directories of
``sst1mpipe/resources/reference``, e.g. the SST-1M Crab paper, ``crab_paper_2025/<mode>/ze<z>``, see
``sst1mpipe-plot-irfs --help``):

.. code-block:: bash

   sst1mpipe-plot-irfs --irf stereo=$MC_DIRECTORY/irf/ze20/paper/stereo/ze20 \
       --reference "paper 30°=ref:crab_paper_2025/stereo/ze30" \
       --reference "paper 20°=ref:crab_paper_2025/stereo/ze20" -o plots_paper
