namespace ProteomIQon

open System
open System.IO
open CLIArgumentParsing
open Argu
open System.Reflection
open ProteomIQon.Core.InputPaths
open ProteomIQon.Core
open ProteomIQon

module console1 =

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
        let f = results.Contains FixFiles
        Directory.CreateDirectory(o) |> ignore
        Logging.generateConfig o
        let logger = Logging.createLogger "MzMLToMzLite"
        Logging.traceFailure logger (fun () ->
            logger.Info (sprintf "InputFilePath -i = %A" i)
            logger.Info (sprintf "OutputFilePath -o = %s" o)
            logger.Info (sprintf "ParamFilePath -p = %s" p)
            logger.Trace (sprintf "CLIArguments: %A" results)
            let processParams =
                Json.ReadAndDeserialize<Dto.PreprocessingParams> p
                |> Dto.PreprocessingParams.toDomain

            let files = 
                parsePaths (fun path -> MzIO.Reader.getMzMLFiles path) i
                |> Array.ofSeq

            if files.Length = 1  then
                logger.Info "single file"
                logger.Trace (sprintf "Preprocessing %s" files.[0])
                MzMLIonMobilityToMzLite.processFile processParams f o files.[0]
            else
                logger.Info "multiple files"
                logger.Trace (sprintf "Preprocessing multiple files: %A" files)
                let c =
                    match results.TryGetResult Parallelism_Level with
                    | Some c    -> c
                    | None      -> 1
                logger.Trace (sprintf "Program is running on %i cores" c)
                // every file is converted by a process of its own
                let others =
                    results.GetAllResults()
                    |> List.filter (function InstrumentOutput _ | Parallelism_Level _ -> false | _ -> true)
                files
                |> Array.map (fun file -> file, parser.PrintCommandLineArguments (InstrumentOutput [file] :: others))
                |> FileParallelism.runFiles c
            logger.Info "Done"
            0)