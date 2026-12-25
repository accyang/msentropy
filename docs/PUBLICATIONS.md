# Publications that report multiscale or sample entropy

Studies from the Laboratory of Precision Psychiatry and its collaborators that
computed multiscale entropy (MSE) or sample entropy (SampEn), with the settings
each one used. The list was drawn from the laboratory's publication list
(<https://precisionpsychiatry.org/publications/>) on 25 December 2026.

It is a guide to how the method has been applied, not a statement about
software: most papers do not name the code they used, and one (Cheng et al.,
2009) states that it used the PhysioNet algorithms.

How each entry was checked:

- **Methods read** — the settings are stated in the paper's methods, which
  were read in full text on PubMed Central.
- **Abstract only** — only the PubMed abstract was read. Settings marked
  *as cited* come from a later paper of the same group that states them and
  attributes them to this one; they were not read in the paper itself.
- **Record only** — the paper is not indexed in PubMed; its DOI was confirmed
  but the paper was not read.

All DOIs resolve to the titles given (checked with PubMed and scite).

## Resting-state fMRI

| Paper | Signal and sample | Settings | Checked |
|---|---|---|---|
| Yang AC, Huang CC, Yeh HL, Liu ME, Hong CJ, et al. Complexity of spontaneous BOLD activity in default mode network is correlated with cognitive function in normal male elderly: a multiscale entropy analysis. *Neurobiol Aging*. 2013;34(2):428-438. [doi:10.1016/j.neurobiolaging.2012.05.004](https://doi.org/10.1016/j.neurobiolaging.2012.05.004). PMID 22683008 | Resting BOLD; 99 older and 56 younger men | MSE. *As cited*: m = 1, r = 0.35, scales 1-5 | Abstract only |
| Yang AC, Huang CC, Liu ME, Liou YJ, Hong CJ, et al. The APOE ɛ4 allele affects complexity and functional connectivity of resting brain activity in healthy adults. *Hum Brain Mapp*. 2014;35(7):3238-3248. [doi:10.1002/hbm.22398](https://doi.org/10.1002/hbm.22398). PMID 24193893 | Resting BOLD, voxel-wise; 100 younger and 112 older adults | MSE. *As cited*: m = 1, r = 0.35, scales 1-5 | Abstract only |
| Yang AC, Hong CJ, Liou YJ, Huang KL, Huang CC, et al. Decreased resting-state brain activity complexity in schizophrenia characterized by both increased regularity and randomness. *Hum Brain Mapp*. 2015;36(6):2174-2186. [doi:10.1002/hbm.22763](https://doi.org/10.1002/hbm.22763). PMID 25664834 | Resting BOLD; 105 patients with schizophrenia and 210 controls | MSE profiles across scales. *As cited*: m = 1, r = 0.35, scales 1-5 | Abstract only |
| Hager B, Yang AC, Brady R, Meda S, Clementz B, et al. Neural complexity as a potential translational biomarker for psychosis. *J Affect Disord*. 2017;216:89-99. [doi:10.1016/j.jad.2016.10.016](https://doi.org/10.1016/j.jad.2016.10.016). PMID 27814962 | Resting BOLD, voxel-wise; TR 1.5 s, more than 200 volumes; 330 probands, 230 relatives, 156 controls | MSE, m = 1, r = 0.35, scales 1-5; slope of entropy across scales | Methods read |
| Yang AC, Tsai SJ, Lin CP, Peng CK. A strategy to reduce bias of entropy estimates in resting-state fMRI signals. *Front Neurosci*. 2018;12:398. [doi:10.3389/fnins.2018.00398](https://doi.org/10.3389/fnins.2018.00398). PMID 29950971 | Resting BOLD, voxel-wise; TR 2.5 s, 195 volumes; 354 healthy adults | Methods study. Tested m = 1-4, r = 0.05-0.80, scales 1-5. Recommends m = 1 with r = 0.20-0.45 (lowest error at r = 0.30) for the mean over scales 1-5 | Methods read |
| Shen CL, Tsai SJ, Lin CP, Yang AC. Progressive brain abnormalities in schizophrenia across different illness periods: a structural and functional MRI study. *Schizophrenia (Heidelb)*. 2023;9(1):2. [doi:10.1038/s41537-022-00328-7](https://doi.org/10.1038/s41537-022-00328-7). PMID 36604437 | Resting BOLD, voxel-wise; TR 2.5 s, 195 volumes; 115 patients and 230 controls | SampEn at a single scale; m and r are not stated in the paper | Methods read |
| Chi IJ, Tsai SJ, Chen CH, Yang AC. Identifying distinct developmental patterns of brain complexity in autism: a cross-sectional cohort analysis using the Autism Brain Imaging Data Exchange. *Psychiatry Clin Neurosci*. 2025;79(3):98-107. [doi:10.1111/pcn.13780](https://doi.org/10.1111/pcn.13780). PMID 39797542 | Resting BOLD (ABIDE I), voxel-wise then averaged in 90 AAL regions; 519 autistic and 568 neurotypical participants | SampEn, m = 1, r = 0.15, scale 1 | Methods read |

The settings marked *as cited* for the 2013, 2014 and 2015 papers are stated by
Hager et al. (2017) and Yang et al. (2018). The laboratory's own fMRI analysis
scripts use the same values: m = 1, r = 0.35, scales 1-5.

## EEG and MEG

| Paper | Signal and sample | Settings | Checked |
|---|---|---|---|
| Yang AC, Wang SJ, Lai KL, Tsai CF, Yang CH, et al. Cognitive and neuropsychiatric correlates of EEG dynamic complexity in patients with Alzheimer's disease. *Prog Neuropsychopharmacol Biol Psychiatry*. 2013;47:52-61. [doi:10.1016/j.pnpbp.2013.07.022](https://doi.org/10.1016/j.pnpbp.2013.07.022). PMID 23954738 | EEG; 108 patients with Alzheimer's disease | MSE. *As cited*: scales 1-20 (Fan et al., 2018, who used m = 2, r = 0.15) | Abstract only |
| Liang WK, Lo MT, Yang AC, Peng CK, Cheng SK, et al. Revealing the brain's adaptability and the transcranial direct current stimulation facilitating effect in inhibitory control by multiscale entropy. *NeuroImage*. 2014;90:218-234. [doi:10.1016/j.neuroimage.2013.12.048](https://doi.org/10.1016/j.neuroimage.2013.12.048). PMID 24389016 | EEG during a stop-signal task, with tDCS | MSE; settings not read | Abstract only |
| Wang CH, Tsai CL, Tseng P, Yang AC, Lo MT, et al. The association of physical activity to neural adaptability during visuo-spatial processing in healthy elderly adults: a multiscale entropy analysis. *Brain Cogn*. 2014;92:73-83. [doi:10.1016/j.bandc.2014.10.006](https://doi.org/10.1016/j.bandc.2014.10.006). PMID 25463141 | EEG during visuo-spatial tasks; 48 older adults | MSE; settings not read | Abstract only |
| Fan M, Yang AC, Fuh JL, Chou CA. Topological pattern recognition of severe Alzheimer's disease via regularized supervised learning of EEG complexity. *Front Neurosci*. 2018;12:685. [doi:10.3389/fnins.2018.00685](https://doi.org/10.3389/fnins.2018.00685). PMID 30337850 | Resting EEG, eyes closed; 19 channels at 256 Hz, 10-s epochs; 123 participants | MSE, m = 2, r = 0.15, scales 1-20 | Methods read |
| Hager BM, Yang AC, Gutsell JN. Measuring brain complexity during neural motor resonance. *Front Neurosci*. 2018;12:758. [doi:10.3389/fnins.2018.00758](https://doi.org/10.3389/fnins.2018.00758). PMID 30425614 | EEG at rest and during action observation; 500 Hz, 14,000 points; 45 adults | MSE, m = 2, r = 0.15, scales 1-20; mean over scales | Methods read |
| Hou F, Yu Z, Peng CK, Yang A, Wu C, Ma Y. Complexity of wake electroencephalography correlates with slow wave activity after sleep onset. *Front Neurosci*. 2018;12:809. [doi:10.3389/fnins.2018.00809](https://doi.org/10.3389/fnins.2018.00809). PMID 30483046 | Wake EEG before sleep; 125 Hz, 5 min; 103 adults | MSE, m = 2, r = 0.15, scales 1-30; mean over scales 1-30. The paper supplies its own MATLAB code | Methods read |
| Hsu CF, Chao HH, Yang AC, Yeh CW, Hsu L, Chi S. Discrimination of severity of Alzheimer's disease with multiscale entropy analysis of EEG dynamics. *Appl Sci*. 2020;10(4):1244. [doi:10.3390/app10041244](https://doi.org/10.3390/app10041244) | EEG in Alzheimer's disease | MSE; settings not read | Record only |
| Furutani N, Nariya Y, Takahashi T, Noto S, Yang AC, et al. Decomposed temporal complexity analysis of neural oscillations and machine learning applied to Alzheimer's disease diagnosis. *Front Psychiatry*. 2020;11:531801. [doi:10.3389/fpsyt.2020.531801](https://doi.org/10.3389/fpsyt.2020.531801). PMID 33101073 | Resting MEG; 17 patients and 21 controls | MSE of the components of an ensemble empirical mode decomposition, m = 2, r = 0.2, scale factors set per frequency band. This variant is not part of the toolbox | Methods read |
| Tsai HJ, Yang WC, Tsai SJ, Lin CH, Yang AC. Remission of depression is associated with asymmetric hemispheric variation in EEG complexity before antidepressant treatment. *J Affect Disord*. 2021;281:872-879. [doi:10.1016/j.jad.2020.11.041](https://doi.org/10.1016/j.jad.2020.11.041). PMID 33220949 | EEG; 94 patients with major depression | MSE of the alpha-band amplitude from a Hilbert-Huang transform; settings not read. This variant is not part of the toolbox | Abstract only |
| Huang NE, Yuan WS, Yuan F, Guo XM, Yang AC, et al. A fast screen system for dementia based on EEG signals. *Human Brain*. 2025;4(1). [doi:10.37819/hb.1.2068](https://doi.org/10.37819/hb.1.2068) | Resting EEG | Intrinsic multiscale entropy, one of three measures; settings not read. This variant is not part of the toolbox | Record only |

## Heart rate

| Paper | Signal and sample | Settings | Checked |
|---|---|---|---|
| Cheng D, Tsai SJ, Hong CJ, Yang AC. Reduced physiological complexity in robust elderly adults with the APOE ε4 allele. *PLoS One*. 2009;4(11):e7733. [doi:10.1371/journal.pone.0007733](https://doi.org/10.1371/journal.pone.0007733). PMID 19890394 | RR intervals from two-hour daytime Holter ECG, detrended by empirical mode decomposition; 102 older adults | MSE, m = 2, r = 0.15, scales 1-20; sum over scales. Computed with the PhysioNet algorithms | Methods read |
| Yang AC, Tsai SJ, Yang CH, Kuo CH, Chen TJ, Hong CJ. Reduced physiologic complexity is associated with poor sleep in patients with major depression and primary insomnia. *J Affect Disord*. 2011;131(1-3):179-185. [doi:10.1016/j.jad.2010.11.030](https://doi.org/10.1016/j.jad.2010.11.030). PMID 21195485 | RR intervals from 24-hour ECG; 52 patients with major depression, 47 with primary insomnia, 88 controls | MSE; settings not read | Abstract only |
| Chang HC, Huang CJ, Yang AC, Cheng HM, Chuang SY, et al. Role of heart rate variability in association between glomerular hyperfiltration and all-cause mortality. *J Am Heart Assoc*. 2021;10(24):e021585. [doi:10.1161/JAHA.121.021585](https://doi.org/10.1161/JAHA.121.021585). PMID 34889105 | RR intervals from 24-hour ECG; 1,615 participants | SampEn at a single scale; m and r are not stated in the paper | Methods read |

## Reviews and editorials

- Yang AC, Tsai SJ. Is mental illness complex? From behavior to brain. *Prog Neuropsychopharmacol Biol Psychiatry*. 2013;45:253-257. [doi:10.1016/j.pnpbp.2012.09.015](https://doi.org/10.1016/j.pnpbp.2012.09.015). PMID 23089053
- Yang AC, Tsai SJ. Complexity of mental illness: a new research dimension. *Prog Neuropsychopharmacol Biol Psychiatry*. 2013;45:251-252. [doi:10.1016/j.pnpbp.2013.01.018](https://doi.org/10.1016/j.pnpbp.2013.01.018). PMID 23380171
- Ma Y, Shi W, Peng CK, Yang AC. Nonlinear dynamical analysis of sleep electroencephalography using fractal and entropy approaches. *Sleep Med Rev*. 2018;37:85-93. [doi:10.1016/j.smrv.2017.01.003](https://doi.org/10.1016/j.smrv.2017.01.003). PMID 28392169
- Yang AC, Jann K, Michel CM, Wang DJJ. Editorial: Advances in multi-scale analysis of brain complexity. *Front Neurosci*. 2020;14:337. [doi:10.3389/fnins.2020.00337](https://doi.org/10.3389/fnins.2020.00337). PMID 32351357

## Method

- Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of complex physiologic time series. *Phys Rev Lett*. 2002;89(6):068102. [doi:10.1103/PhysRevLett.89.068102](https://doi.org/10.1103/PhysRevLett.89.068102). PMID 12190613
- Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of biological signals. *Phys Rev E*. 2005;71(2):021906. [doi:10.1103/PhysRevE.71.021906](https://doi.org/10.1103/PhysRevE.71.021906). PMID 15783351
- Richman JS, Moorman JR. Physiological time-series analysis using approximate entropy and sample entropy. *Am J Physiol Heart Circ Physiol*. 2000;278(6):H2039-H2049. [doi:10.1152/ajpheart.2000.278.6.H2039](https://doi.org/10.1152/ajpheart.2000.278.6.H2039). PMID 10843903
- Nikulin VV, Brismar T. Comment on "Multiscale entropy analysis of complex physiologic time series". *Phys Rev Lett*. 2004;92(8):089803. [doi:10.1103/PhysRevLett.92.089803](https://doi.org/10.1103/PhysRevLett.92.089803). PMID 14995828
- Goldberger AL, Amaral LA, Glass L, Hausdorff JM, Ivanov PC, et al. PhysioBank, PhysioToolkit, and PhysioNet: components of a new research resource for complex physiologic signals. *Circulation*. 2000;101(23):e215-e220. [doi:10.1161/01.CIR.101.23.e215](https://doi.org/10.1161/01.CIR.101.23.e215). PMID 10851218
