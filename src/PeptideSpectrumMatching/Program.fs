namespace ProteomIQon

open System
open System.IO
open CLIArgumentParsing
open Argu
open PeptideSpectrumMatching
open ProteomIQon.Core
open ProteomIQon.Core.InputPaths

module console1 =
    open BioFSharp.Mz

    [<EntryPoint>]
    let main argv =
        let errorHandler = ProcessExiter(colorizer = function ErrorCode.HelpText -> None | _ -> Some System.ConsoleColor.Red)
        let parser = ArgumentParser.Create<CLIArguments>(programName =  (System.Reflection.Assembly.GetExecutingAssembly().GetName().Name),errorHandler=errorHandler)
        let directory = Environment.CurrentDirectory
        let getPathRelativeToDir = getRelativePath directory
        let results = parser.Parse argv
        let i = results.GetResult InstrumentOutput |> List.map getPathRelativeToDir
        let o = results.GetResult OutputDirectory  |> getPathRelativeToDir
        let p = results.GetResult ParamFile        |> getPathRelativeToDir
        let d = results.GetResult PeptideDataBase  |> getPathRelativeToDir
        Directory.CreateDirectory(o) |> ignore
        Logging.generateConfig o
        let logger = Logging.createLogger "PeptideSpectrumMatching"
        Logging.traceFailure logger (fun () ->
            logger.Info (sprintf "InputFilePath -i = %A" i)
            logger.Info (sprintf "OutputFilePath -o = %s" o)
            logger.Info (sprintf "ParamFilePath -p = %s" p)
            logger.Info (sprintf "Peptide data base -d = %s" d)
            logger.Trace (sprintf "CLIArguments: %A" results)
            let p =
                Json.ReadAndDeserialize<Dto.PeptideSpectrumMatchingParams> p
                |> Dto.PeptideSpectrumMatchingParams.toDomain
            if not (File.Exists d) then
                failwith "The given path to the peptide data base is not a valid file path."
            logger.Trace (sprintf "Database found at given location (%s)" d)
            let files =
                parsePaths MzIO.Reader.getMzLiteMzMLPaths i
                |> Array.ofSeq
            if files.Length = 1 then
                logger.Info (sprintf "single file")
                use dbConnection = SearchDB.getDBConnection d
                let sdbParams = SearchDB.getSDBParamsByCn dbConnection
                logger.Trace "Reading the peptide table."
                let table = loadPeptideTable dbConnection
                logger.Trace (sprintf "Peptide table ready: %i mod sequences." table.ModSequenceID.Length)
                logger.Trace (sprintf "Scoring spectra for %s" files.[0])
                scoreSpectra p o sdbParams table files.[0]
            else
                logger.Info (sprintf "multiple files")
                logger.Trace (sprintf "Scoring multiple files: %A" files)
                let c =
                    match results.TryGetResult Parallelism_Level with
                    | Some c    -> c
                    | None      -> 1
                logger.Trace (sprintf "Program is running on %i cores" c)
                // every file is scored by a process of its own with the arguments of this call
                let others =
                    results.GetAllResults()
                    |> List.filter (function InstrumentOutput _ | Parallelism_Level _ -> false | _ -> true)
                files
                |> Array.map (fun file -> file, parser.PrintCommandLineArguments (InstrumentOutput [file] :: others))
                |> FileParallelism.runFiles c
            logger.Info "Done"
            0)
