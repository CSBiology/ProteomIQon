#### 0.1.1 - Wednesday, December 2, 2026
* Update BioFSharp.Mz to 0.2.4
* Stop creating the index on the peptide database
* Quantify every file in its own process, at most -c at a time. When a file fails, the other files are still quantified and the tool exits with an error at the end

#### 0.1.0 - Monday, November 16, 2026
* Read the isotope patterns of the precursor ions from the table IsotopePattern of the peptide data base where PSMStatistics stored them and compute them otherwise; the results do not change
* Skip with a warning the spectrum descriptions that cannot be read and the MS1 spectra without a finite scan time or an ID
* Update BioFSharp.Mz to 0.2.2
* Read the spectra faster with the same results
* Compute the ALS baseline faster with the same values
* Update BioFSharp.Mz to 0.2.3
* Speed up the wavelet peak detection with the same results
* Update MzIO to 0.1.8, MzIO.Processing to 0.1.8, MzIO.SQL to 0.1.10 and MzIO.MzML to 0.1.11
* Write AlignmentQValue 0 instead of NaN for the .quant rows
* Write the diagnostic charts faster with the same content
* Write an empty .quant with a warning for a run without PSMs instead of stopping
* Use the Wavelet settings of the parameter file in the wavelet peak detection; they were ignored before
* Default to MinPeakDistance 0.1 min
* Pick the top PSMs of TopKPSMs by ModelScore instead of SequestScore
* Quantify ions with short XIC traces, on which the wavelet peak detection failed
* Lower the memory with the same results
* Add the parameter QualityFilterLog2Limit (default 2): the quality filter keeps the rows with -limit < log2 ((area / median area) / (apex / median apex)) < limit
* Add the parameter CentrePSMs (default 3): the number of PSMs with the highest summed matched fragment intensity whose weighted scan time centres the XIC
* Add IonMobilityWindow to XicExtraction, as in PSMBasedQuantificationTIMs; this tool ignores it
* Breaking: parameter files of earlier releases stop the tool; they need CentrePSMs and QualityFilterLog2Limit
* Add the parameter RequirePeakAtScanTime (default true): an ion is quantified only when a peak contains the weighted scan time of its PSMs, and its labeled partner only when a peak of the partner trace contains the expected scan time; false takes the peak with the closest apex when no peak contains the scan time
* Fit the m/z correction of a run in ppm over scan time and m/z; MzWindow_Da Estimate stays four standard deviations of the precursor m/z offsets
* Drop the rows with a non-finite or non-positive quantity or apex intensity in the quality filter, as PSMBasedQuantificationTIMs does; with N15Labeling a row whose labeled partner could not be quantified is dropped
* Add the column IonMobilityCentre as the last column of the .quant; it is NaN, as the tool reads no ion mobility

#### 0.0.12 - Wednesday, September 2, 2026
* Fall back to a median mz correction when the smoothing spline cannot be fitted on sparse data
* Write a header only output file instead of failing when no peptide ion could be quantified
* Update to .NET 10
* Update System.Data.SQLite.Core to 1.0.119 for the memory access fix
* Update BioFSharp to 2.0.0, BioFSharp.Mz to 0.2.1, FSharpAux to 2.1.0, FSharp.Stats to 0.6.0 and Plotly.NET to 6.0.0-preview.2

#### 0.0.11 - Sunday, March 23, 2025
* Add Ion Mobility to output type

#### 0.0.10 - Monday, March 10, 2025
* Update to .NET 8

#### 0.0.9 - Monday, February 13, 2023
* Add Alignment Score fields to quantification results

#### 0.0.8 - Tuesday, April 26, 2022
* Constrain delta to be < 0.1 for mz error correction

#### 0.0.7 - Friday, August 20, 2021
* refine error logging
* improve mz refinement and added estimation for mz Window
* improve precursor accuracy calculation

#### 0.0.5 - Friday, June 18, 2021
* add flag to trigger name based file matching
* add flag to trigger the creation of diagnostic charts

#### 0.0.4 - Friday, May 14, 2021
* update MzLite version to 0.1.1

#### 0.0.3 - Tuesday, May 5, 2021
* change relative file path handling

#### 0.0.2 - Tuesday, May 5, 2021
* Update PeptideSpectrumMatching Params
* Add tools

#### 0.0.1 - Tuesday, April 30, 2021
* Initial release
