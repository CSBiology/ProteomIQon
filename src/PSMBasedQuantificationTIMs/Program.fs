namespace ProteomIQon

open System
open System.IO
open CLIArgumentParsing
open Argu
open PSMBasedQuantificationTIMs
open System.Reflection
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
        let ii = results.GetResult ScoredPSMs      |> List.map getPathRelativeToDir
        let p = results.GetResult ParamFile        |> getPathRelativeToDir
        let o = results.GetResult OutputDirectory  |> getPathRelativeToDir
        let d = results.GetResult PeptideDataBase  |> getPathRelativeToDir
        let mf = results.Contains MatchFiles
        let dc = results.Contains DiagnosticCharts
        let z = results.Contains ZipCharts
        Core.Charts.useReferenceEqualityForJson ()
        Logging.generateConfig o
        let logger = Logging.createLogger "PSMBasedQuantification"
        Logging.traceFailure logger (fun () ->
            logger.Info (sprintf "InputFilePath -i = %A" i)
            logger.Info (sprintf "ScoredPSMsPath -ii = %A" ii)
            logger.Info (sprintf "OutputFilePath -o = %s" o)
            logger.Info (sprintf "ParamFilePath -p = %s" p)
            logger.Trace (sprintf "CLIArguments: %A" results)
            Directory.CreateDirectory(o) |> ignore
            let p =
                Json.ReadAndDeserialize<Dto.QuantificationParams> p
                |> Dto.QuantificationParams.toDomain
            if p.CentrePSMs < 1 then
                failwith "CentrePSMs must be at least 1."
            if not (p.QualityFilterLog2Limit > 0.) then
                failwith "QualityFilterLog2Limit must be greater than 0."
            match p.XicExtraction.IonMobilityWindow with
            | Domain.Window.Fixed v when not (v > 0.) -> failwith "IonMobilityWindow Fixed needs a value greater than 0."
            | Domain.Window.Estimate -> failwith "IonMobilityWindow Estimate is only available in AlignmentBasedQuantification; use Fixed."
            | _ -> ()
            if not (File.Exists d) then
                failwith "The given path to the instrument output is neither a valid file path nor a valid directory path."
            logger.Trace (sprintf "Database found at given location (%s)" d)
            let mzfiles = 
                parsePaths MzIO.Reader.getMzLiteMzMLPaths i
                |> Array.ofSeq
            let pepfiles = 
                parsePaths (fun path -> Directory.GetFiles(path,("*.qpsm"))) ii
                |> Array.ofSeq
            logger.Trace (sprintf "mz files : %A" mzfiles)
            logger.Trace (sprintf "PEP files : %A" pepfiles)
            let mzFilesAndPepFiles =
                if mzfiles.Length = 1 && pepfiles.Length = 1 then
                    [| mzfiles.[0], pepfiles.[0] |]
                elif mf then
                    mzfiles
                    |> Array.choose (fun mzFilePath ->
                        match pepfiles  |> Array.tryFind (fun pepFilePath -> (Path.GetFileNameWithoutExtension pepFilePath) = (Path.GetFileNameWithoutExtension mzFilePath)) with
                        | Some pepFile -> Some(mzFilePath,pepFile)
                        | None ->
                            logger.Trace (sprintf "no qpsmFileFor %s" mzFilePath)
                            None
                    )
                else
                    Array.zip mzfiles pepfiles
            if mzFilesAndPepFiles.Length = 1 then
                logger.Info "single file"
                let mzFile, pepFile = mzFilesAndPepFiles.[0]
                use dbConnection = SearchDB.getDBConnection d
                quantifyPeptides dc z p o dbConnection mzFile pepFile
            else
                logger.Info "multiple files"
                if mzfiles.Length <> mzFilesAndPepFiles.Length then
                    logger.Info (sprintf "There are %i mzFiles but %i files containing scored PSMs" mzfiles.Length pepfiles.Length)
                let c =
                    match results.TryGetResult Parallelism_Level with
                    | Some c    -> c
                    | None      -> 1
                logger.Trace (sprintf "Program is running on %i cores" c)
                // every file is quantified by a process of its own
                let others =
                    results.GetAllResults()
                    |> List.filter (function InstrumentOutput _ | ScoredPSMs _ | MatchFiles | Parallelism_Level _ -> false | _ -> true)
                mzFilesAndPepFiles
                |> Array.map (fun (mzFile, pepFile) ->
                    mzFile, parser.PrintCommandLineArguments (InstrumentOutput [mzFile] :: ScoredPSMs [pepFile] :: others))
                |> FileParallelism.runFiles c
            logger.Info "Done"
            0)