namespace ProteomIQon

open Argu

module CLIArgumentParsing = 
    open System.IO
    
    type IOType =
        | Directory of string
        | Path      of string

    type CLIArguments =
        | [<Mandatory>] [<AltCommandLine("-i")>] PSMs of path:string list
        | [<Mandatory>] [<AltCommandLine("-d")>] PeptideDataBase of path:string 
        | [<Mandatory>] [<AltCommandLine("-o")>] OutputDirectory  of path:string 
        | [<Mandatory>] [<AltCommandLine("-p")>] ParamFile of path:string
        | [<Unique>]    [<AltCommandLine("-dc")>] DiagnosticCharts 
        | [<Unique>]    [<AltCommandLine("-c")>] Parallelism_Level of level:int
        | [<Unique>] [<Hidden>] Scoring_Only
        | [<Unique>]    [<AltCommandLine("-l")>] Log_Level of level:int
        | [<Unique>]    [<AltCommandLine("-v")>] Verbosity_Level of level:int
    with
        interface IArgParserTemplate with
            member s.Usage =
                match s with
                | PSMs _                -> "Specify the peptide spectum matches (PSMs) to be scored, either specify a file directory containing the files to be analyzed or specify the file path of a single .psm file."
                | PeptideDataBase  _    -> "Specify the file path of the peptide data base."
                | OutputDirectory  _    -> "Specify the output directory."
                | ParamFile _           -> "Specify parameter file for computation of psm statistics."
                | DiagnosticCharts _    -> "Set to save diagnostic charts to the output directory."
                | Parallelism_Level _   -> "Number of .psm files scored at the same time, each in its own process. The isotope patterns are stored in at most this many parts."
                | Scoring_Only          -> "Score the files without storing the isotope patterns. The calling process stores them."
                | Log_Level _           -> "Set the log level."
                | Verbosity_Level _     -> "Set the verbosity level."
