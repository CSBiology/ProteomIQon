#### 0.1.1 - Wednesday, December 2, 2026
* Update BioFSharp.Mz to 0.2.4
* Convert every file in its own process, at most -c at a time. When a file fails, the other files are still converted and the tool exits with an error at the end
* Use the workstation garbage collector

#### 0.1.0 - Monday, November 16, 2026
* Update BioFSharp.Mz to 0.2.2
* Update BioFSharp.Mz to 0.2.3
* Update MzIO to 0.1.8, MzIO.Processing to 0.1.8, MzIO.SQL to 0.1.10 and MzIO.MzML to 0.1.11

#### 0.0.10 - Wednesday, September 2, 2026
* Update to .NET 10
* Update System.Data.SQLite.Core to 1.0.119 for the memory access fix
* Update BioFSharp.Mz to 0.2.1 and FSharp.Stats to 0.6.0

#### 0.0.9 - Monday, March 10, 2025
* Update to .NET 8
* Add option to fix mzml files converted with "&quot"

#### 0.0.8 - Tuesday, April 26, 2022
* Check scan time unit during conversion and convert it to minutes

#### 0.0.7 - Monday, October 25, 2021
* Change peak retrieving function from map to sequential read function to reduce memory requirement
* Try inserting model present in mzML file

#### 0.0.6 - Wednesday, June 23, 2021
* add different file endings in directory search for case sensitive os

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
