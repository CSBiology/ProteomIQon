#### 0.1.1 - Wednesday, December 2, 2026
* Update BioFSharp.Mz to 0.2.4
* Store a peptide without its initiator methionine as a peptide of its own with its own protein link. A sequence has one entry, and a peptide that is internal in one protein and the N-terminus of another without its initiator methionine is linked to both proteins
* Keep the peptides from MinPepLength to MaxPepLength residues inclusive and apply MaxMass
* Add the fixed modifications to residues that carry a protein terminal modification. Peptides with an acetylated protein N-terminal cysteine now carry the fixed cysteine modification. They were 57.021 Da too light with carbamidomethylation and could not be identified
* With the modification aggregation of the protein quantification tools switched on, a peptide and its form without the initiator methionine are two peptides
* Store the modified forms of every occurrence of a peptide sequence once each, so that the forms of a sequence do not depend on the order of the proteins in the FASTA file
* Breaking: peptide databases built by earlier versions have to be deleted and rebuilt, and the outputs of the tools that follow depend on the database (they hold its peptide identifiers) and have to be produced again with the rebuilt database

#### 0.1.0 - Monday, November 16, 2026
* Update BioFSharp.Mz to 0.2.2
* Update BioFSharp.Mz to 0.2.3
* Default to MinPepLength 6

#### 0.0.10 - Wednesday, September 2, 2026
* Update to .NET 10
* Update BioFSharp.Mz to 0.2.1

#### 0.0.9 - Tuesday, March 18, 2025
* Add additional modification options

#### 0.0.8 - Monday, March 10, 2025
* Update to .NET 8

#### 0.0.7 - Friday July 2, 2021
* Add support for additional isotopic modifications.
* Add support for additional proteases

#### 0.0.6 - Saturday June 19, 2021
* Now additional indices are set on data base.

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
