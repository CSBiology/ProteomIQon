#### 0.1.1 - Wednesday, December 2, 2026
* Update BioFSharp.Mz to 0.2.4
* Convert every file in its own process, at most -c at a time. When a file fails, the other files are still converted and the tool exits with an error at the end
* Use the workstation garbage collector

#### 0.1.0 - Monday, November 16, 2026
* Convert faster with the same mzlite files and use MzIO 0.1.8, MzIO.Processing 0.1.8, MzIO.SQL 0.1.10 and MzIO.MzML 0.1.11 (faster JSON)
* Update BioFSharp.Mz to 0.2.2
* Update BioFSharp.Mz to 0.2.3
* Update NLog to 4.7.11

#### 0.0.3 - Wednesday, September 2, 2026
* Add the FixFiles flag (-f) from MzMLToMzLite to strip "&quot" from mzML files before conversion
* Update to .NET 10
* Update System.Data.SQLite.Core to 1.0.119 for the memory access fix
* Update BioFSharp.Mz to 0.2.1 and FSharp.Stats to 0.6.0

#### 0.0.2 - Sunday, March 23, 2025
* Remove binning

#### 0.0.1 - Sunday, March 23, 2025
* Initial release
