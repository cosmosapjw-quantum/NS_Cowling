# A NICER View of the Nearest and Brightest Millisecond Pulsar: PSR J0437–4715

Authors:
    Choudhury D., Salmi T., Vinciguerra S., Riley T.E., Kini, Y., Watts A.L., Dorsman B., Bogdanov S., Guillot S., Ray P.S., Reardon D.J., Remillard R.A., Bilous A.V., Huppenkothen D., Lattimer J.M., Rutherford N., Arzoumanian Z., Gendreau K., Morsink S.M., Ho W.C.G.

This is a basic reproduction package for the Letter "A NICER View of the Nearest and Brightest Millisecond Pulsar: PSR J0437–4715" by [Choudhury et al. (2024)](https://doi.org/10.3847/2041-8213/ad5a6f). The full package including all the data, almost directly executable model scripts for inference runs, directly executable postprocessing scripts, and outputs are found in ``PSR_J0437_4715_NICER_XPSI_analysis.tar.gz``. The mass-radius samples and the contour files for the headline run are found in ``headline_result_samples_and_contours.tar.gz``.


## Data

The J0437 data set files used in this work: 

* NICER Delta data sets:
    - ``J0437_prodcuts/Delta/nixtiaveonaxis20170601v004_offaxis_d51_arf.txt`` = Delta Ancillary Response 
    File (ARF).
    - ``J0437_prodcuts/Delta/DELTA_J0437-4715_rsp_matrix_beta1.txt`` = Delta combined response file (RSP).
    - ``J0437_prodcuts/Delta/DELTA_J0437-4715_channel_energies_beta1.txt`` = Channel nominal energy bounds.
    - ``J0437_prodcuts/Delta/DELTA_J0437-4715_events_beta1_noTime_invertedPIPP.txt`` = Full XTI event list.
    - ``J0437_prodcuts/Delta/DELTA_J0437-4715_events_beta1_ch30_300_matrix.txt`` = XTI count matrix over 
    channels[30,300) used in the analyses.
    - ``J0437_prodcuts/Delta/DELTA_J0437-4715_beta1-srcbkg.txt`` = Space weather estimate.

* NICER 3C50 data sets:
    - ``J0437_prodcuts/3c50/nicer-consim135p-teamonly-array50_arf.txt`` = 3C50 Ancillary Response File (ARF).
    - ``J0437_prodcuts/3c50/nicer-rmf6s-teamonly-array50_full_matrix.txt`` = 3C50 Response Matrix Files (RMF).
    - ``J0437_prodcuts/3c50/nicer-rmf6s-teamonly-array50_full_energy_bounds.txt`` = Channel nominal energy bounds.
    - ``J0437_prodcuts/3c50/j0437_3c50_cl_evt_merged_phase.txt`` = Full XTI event list.
    - ``J0437_prodcuts/3c50/j0437_3c50_cl_evt_merged_phase_converted_to_counts.txt`` = XTI count matrix over channels[30,300) used in the analyses.
    - ``J0437_prodcuts/3c50/rj0437_3c50_bg_pha_spec.txt`` = 3C50 background estimate.
    - ``J0437_prodcuts/3c50/rscale42_rxj0437_ep.pha`` = 3C50 spectrum of the nearby AGN RX J0437.4−4711.
    
* XMM data sets:
    - ``J0437_prodcuts/XMM/MOS1/j0437_merged_resp_uncomp_mos1.txt`` = Combined response file of MOS1 (RSP).
    - ``J0437_prodcuts/XMM/MOS2/j0437_merged_resp_uncomp_mos2.txt`` = Combined response file of MOS2 (RSP).
    - ``J0437_prodcuts/XMM/j0437_merged_channel-energy_mapping_mos12.txt`` = Channel nominal energy bounds for MOS1 and MOS2. 
    - ``J0437_prodcuts/XMM/MOS1/j0437_merged_spec_mos1.txt`` = MOS1 count matrix.
    - ``J0437_prodcuts/XMM/MOS2/j0437_merged_spec_mos2.txt`` = MOS2 count matrix.
    - ``J0437_prodcuts/XMM/MOS1/j0437_merged_bkg_mos1.txt`` = MOS1 background estimate.
    - ``J0437_prodcuts/XMM/MOS2/j0437_merged_bkg_mos2.txt`` = MOS2 background estimate.

We also use the following model data regarding the neutron star atmosphere and interstellar absorption:

* ``model_data/nsx_H_v200804.out`` = NSX fully-ionized nonmagnetic hydrogen (nsxH) atmosphere emergent intensity table.
* ``model_data/interstellar_phot_frac.txt`` = Interstellar attenuation fraction table at a fiducial column density.


## Software

We use the X-PSI software (hosted @ https://github.com/xpsi-group/xpsi) to model the data, infer the neutron star parameters, and postprocess the output. For the inference runs, we used versions ranging from v0.7.0 to v1.2.1.  The version number for each run can be checked from the first printed lines of ``out_*`` files in the output directories for each model. In all cases, X-PSI was installed using the numerical atmosphere extension. The final postprocessing scripts (producing most figures) were run using v2.2.2 of X-PSI.

If you want to use a specific version, you can ``git checkout`` the corresponding tag of the X-PSI repository. Note that versions v1.2.1 and older were originally scripted using Python2, but the files provided in this repository have been translated to Python3 for ease of use, and can be executed using later versions (upto v2.2.2) of X-PSI. It is generally recommended to use more up-to-date versions of X-PSI.


## Figures and Tables

The figures of the publication, corresponding to this repository, can be reproduced using the notebooks found here. Once the repository has been downloaded and X-PSI installed, these notebooks can be run without further changes. Here we list which notebooks should be executed to produce each of them (the pre-executed figures can also be viewed in the notebooks). Note that the notebooks also contain additional figures, not reported in the paper, to aid with further exploration. The cell blocks to be executed to obtain the figures in the paper have been described in in-line markdown cells.
* ``ST_U/postprocessing_metadata_ST_U_Delta.py``: Figure B.1 (ApJL; numbered 17 in arXiv).
* ``ST_U/postprocessing_ST_U_3C50.ipynb``: Figures 3, 4, 5, B.2 (ApJL; numbered 18 in arXiv), B.3 (ApJL; numbered 10 in arXiv).
* ``ST_PDT/postprocessing_ST_PDT_Delta_SW.ipynb``: Figure B.4 (ApJL; numbered 20 in arXiv).
* ``ST_PDT/postprocessing_ST_PDT_3C50.ipynb``: Figures 6, 7, B.5 (ApJL; numbered 21 in arXiv).
* ``CST_PDT/postprocessing_CST_PDT_3C50.ipynb``: Figures 8, 9, 10, 11, 12, 13, 14, 15, B.6 (ApJL; numbered 22 in arXiv), B.7 (ApJL; numbered 23 in arXiv).

There is no single script to obtain the numerical values shown in Table A.1 (ApJL; nunmbered 4 in arXiv). However, the information shown is based on outputs of the analysis notebook ``CST_PDT/postprocessing_CST_PDT_3C50.ipynb`` and the MultiNest ``CST_PDT/CST_PDT_outputs/3C50_BKG_AGN_smooth_3sigma_hiMN_lowXPSI_res/resume7/nlive20000_expf3.3_noCONST_noMM_tol0.1stats.dat`` output file.



## Analysis scripts for inference runs

We also provide the analysis scripts (modules calling X-PSI routines) used to produce the posterior samples for all the models.

All the module directories (e.g. ``CST_PDT/_auto_modules/``) include main files (named e.g., ``main_3C50_BKG_AGN_smooth_3sigma.py``), which are the scripts used to obtain the posterior samples in the computer cluster. The other Python scripts (e.g. ``CustomPhotosphere.py`` etc.) that the main scripts import are also included in the same directory. The job is submitted to the cluster using a batch script. An example batch script ``example_job_script.sh`` has been provided. To experiment with the scripts locally, one could do it by going to the model directory (e.g. ``CST_PDT/``) and running e.g. ``python _auto_modules/main_3C50_BKG_AGN_smooth_3sigma.py @config_3C50_BKG_AGN.ini``.

The full list of all the main scripts saved in this package is presented below:

* ``CST_PDT/_auto_modules/main_3C50_BKG_AGN_smooth_3sigma_hiMN_lowXPSI.py``: The headline high resolution NICER-only (3C50) CST+PDT run including lower and upper background limits (involving AGN estimate) with 20,000 live points.
* ``CST_PDT/_auto_modules/main_3C50_NoBKG_hiMN_lowXPSI.py``: NICER-only (3C50) high resolution CST+PDT run involving no background constraints with 20,000 live points.
* ``CST_PDT/_auto_modules_NICERxXMM/main.py``: Joint NICER (3C50) and XMM CST+PDT run involving both lower and upper limits for both instruments with 4000 live points.
* ``CST_PDT/_auto_modules/main_3C50_BKG_AGN_smooth_3sigma.py``: NICER-only (3C50) CST+PDT including lower and upper background limits (involving AGN estimate) with 4000 live points.
* ``CST_PDT/_auto_modules/main_3C50_BKG_lower_smooth_3sigma.py``: NICER-only (3C50) CST+PDT including only a lower background limit (involving AGN estimate) with 4000 live points.
* ``CST_PDT/_auto_modules/main_3C50_NoBKG.py``: NICER-only (3C50) CST+PDT run involving no background constraints with 4000 live points.
* ``CST_PDT/_auto_modules/main_3C50_NoBKG_NoRadio_beta_param.py``: NICER-only (3C50) CST+PDT run involving no background constraints or radio priors with 4000 live points.
* ``ST_PDT/_auto_modules/main_3C50_BKG_AGN_smooth_3sigma.py``: NICER-only (3C50) ST+PDT including lower and upper background limits (involving AGN estimate) with 2000 live points.
* ``ST_PDT/_auto_modules/main_3C50_BKG_lower_smooth_3sigma.py``: NICER-only (3C50) ST+PDT including only a lower background limit (involving AGN estimate) with 2000 live points.
* ``ST_PDT/_auto_modules/main_3C50_NoBKG.py``: NICER-only (3C50) ST+PDT run involving no background constraints with 2000 live points.
* ``ST_PDT/Delta_modules/main.py``: NICER-only (Delta) ST+PDT including only a lower background limit (involving AGN estimate) with 8000 live points.
* ``ST_U/_auto_modules/main_3C50_BKG_DeltaAGN_smooth_3sigma.py``: NICER-only (3C50) ST-U including lower and upper background limits (involving AGN estimate) with 2000 live points.
* ``ST_U/_auto_modules/main_3C50_BKG_DeltaAGN_lower_smooth_3sigma.py``: NICER-only (3C50) ST-U including only a lower background limit (involving AGN estimate) with 2000 live points.
* ``ST_U/_auto_modules/main_3C50_BKG_lower_1sigma.py``: NICER-only (3C50) ST-U including only a lower background limit (testing $n_l = 1$) with 2000 live points. 
* ``ST_U/_auto_modules/main_3C50_BKG_lower_2sigma.py``: NICER-only (3C50) ST-U including only a lower background limit (testing $n_l = 2$) with 2000 live points. 
* ``ST_U/_auto_modules/main_3C50_BKG_lower_3sigma.py``: NICER-only (3C50) ST-U including only a lower background limit (testing $n_l = 3$) with 2000 live points. 
* ``ST_U/_auto_modules/main_3C50_BKG_lower_4sigma.py``: NICER-only (3C50) ST-U including only a lower background limit (testing $n_l = 4$) with 2000 live points. 
* ``ST_U/_auto_modules/main_3C50_BKG_lower_smooth_3sigma``: NICER-only (3C50) ST-U including only a lower background limit (testing $n_l = 3$, smoothed) with 2000 live points. 
* ``ST_U/_auto_modules/main_3C50_NoBKG.py``: NICER-only (3C50) ST-U run involving no background constraints with 2000 live points.
* ``ST_U/Delta_XMM_modules/main_Delta_XMM.py``: Joint NICER (Delta) and XMM ST-U run involving both lower and upper limits for XMM with 4000 live points.
* ``ST_U/Delta_elsewhere_SW_modules/main_Delta_elsewhere_SW.py``: NICER-only (Delta) ST-U run including a lower background limit and ``elsewhere`` component with 4000 live points.
* ``ST_U/Delta_NoBkg_modules/main_Delta_NoBkg.py``: NICER-only (Delta) ST-U run involving no background limits with 4000 live points.

All modules in any of the ``_auto_modules`` directories have been created using ``xpsi.module_generator``.


## Posterior samples

The produced MultiNest posterior samples are provided for all the runs listed above. They can be found in ``*_outputs/*`` directories inside the corresponding model directory. For example, the sample files for the headline results are found in: ``CST_PDT/CST_PDT_outputs/3C50_BKG_AGN_smooth_3sigma_hiMN_lowXPSI_res/`` (the end of the run directory name is the same as the end of the corresponding analysis main script name listed above).
These output files generated by MultiNest are in the same format and follow the same nomenclature as explained in the README of [Riley et al. 2021](https://doi.org/10.5281/zenodo.4697625) (Note: _expf_ in current file names is the inverse of _eff_ in [Riley et al. 2021](https://doi.org/10.5281/zenodo.4697625)). Their names start with a prefix describing the sampling settings used, and end with the following identifiers and file extensions (see also README @ https://github.com/farhanferoz/MultiNest):
* .txt = weighted nested sample file
* ev.dat = accumulated dead points (parameter vectors) ordered in likelihood
* resume.dat = information for run resume, written to disk at higher cadence
* stats.dat = estimators (mode breakdown if "MM" variant activated)
* summary.txt = largely similar to stats.dat but not as human readable
* post_equal_weights.dat = equally weighted posterior samples
* live.points = current live points in the unit hypercube (sampling space)
* phys_live.points = current live points in the parameter space
* phys_live-birth.txt = birth iteration numbers of current live points
* dead-birth.txt = birth iteration numbers of dead points

If only interested in the headline equally-weighted mass and radius samples, they can be found in ``J0437_3C50_BKG_AGN_hiMN_lowXPSI_mrsamples_post_equal_weights.dat`` (in ``headline_result_samples_and_contours/samples/``). In this file, the first column is the mass in solar masses and the second is the equatorial radius in km.

If only interested in the headline mass and radius samples without equal-weighting, they can be found in ``J0437_3C50_BKG_AGN_hiMN_lowXPSI_wmrsamples.dat`` (in ``headline_result_samples_and_contours/samples/``). Here the first column is posterior weight, the second is mass, and the third is radius.

For easier M-R posterior plotting of the headline results, we also have the ````.txt```` and ````.npy```` files: ``J0437_CST_PDT_3C50_BKG_AGN_smooth_3sigma_hiMN_lowXPSI_res_68.*``, ``J0437_CST_PDT_3C50_BKG_AGN_smooth_3sigma_hiMN_lowXPSI_res_95.*``, and ``J0437_CST_PDT_3C50_BKG_AGN_smooth_3sigma_hiMN_lowXPSI_res_99.*`` (all in ``headline_result_samples_and_contours/contours/``) which consist of the iso-density contours enclosing 68.3%, 95.4%, and 99.7% of the 2D marginalized posterior mass, respectively, reported as sequences of points. The first column is the equatorial radius in km, while the second column is the mass in solar masses.


## Contact

If you have questions, comments, or requests, please contact:
Devarshi Choudhury, D.Choudhury@uva.nl,
(in cc) Anna L. Watts, A.L.Watts@uva.nl
