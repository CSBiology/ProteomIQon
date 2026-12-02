namespace ProteomIQon

open Domain
open Dto
open System
open System.IO
open MzIO
open MzIO.IO
open MzIO.Commons.Arrays
open MzIO.Binary
//open MzIO.Bruker
//open MzIO.Wiff
//open MzIO.(*Thermo*)
open MzIO.MzSQL
open MzIO.Model
open MzIO.MetaData.PSIMSExtension
open MzIO.Model.CvParam

module Core =
    
    module MzIO = 

        module Reader = 

            let getMzLiteFiles directoryPath = 
                Directory.GetFiles(directoryPath,("*.mzlite"))   

            let getThermoRawFiles directoryPath = 
                Array.append (Directory.GetFiles(directoryPath,("*.raw"))) (Directory.GetFiles(directoryPath,("*.RAW")))   
                |> Array.distinct

            let getWiffFiles directoryPath = 
                Directory.GetFiles(directoryPath,("*.wiff"))   

            let getBrukerFiles directoryPath = 
                Directory.GetDirectories(directoryPath,("*.d"))   

            let getMzMLFiles directoryPath = 
                [|
                    Directory.GetFiles(directoryPath,("*.mzML"))
                    Directory.GetFiles(directoryPath,("*.mzml"))
                |]
                |> Array.concat
                |> Array.distinct

            let getMSFilePaths directoryPath =
                [|
                    getMzLiteFiles directoryPath
                    getThermoRawFiles directoryPath
                    getWiffFiles directoryPath
                    getBrukerFiles directoryPath
                    getMzMLFiles directoryPath
                |]
                |> Array.concat

            let getMzLiteMzMLPaths directoryPath =
                [|
                    getMzLiteFiles directoryPath
                    getMzMLFiles directoryPath
                |]
                |> Array.concat

            let getReader (instrumentOutput:string) = 
                match System.IO.Path.GetExtension instrumentOutput with 
                | ".mzML" -> 
                    let mzmlReader = new MzIO.IO.MzML.MzMLReader(instrumentOutput) 
                    mzmlReader :> IMzIODataReader
                | ".mzlite" -> 
                    let mzLiteReader = new MzSQL.MzSQL(instrumentOutput)
                    mzLiteReader :> IMzIODataReader
                | _       ->  
                    failwith "Reader could not be opened. Only the formats .mzml or .mzlite (CSBiology) are supported." 
            
            /// Returns the default runID used by manufacturers
            let getDefaultRunID (mzReader:IMzIODataReader) = 
                match mzReader with
                | :? MzSQL as r                 -> "sample=0"
                | :? MzML.MzMLReader as r       -> "sample=0"

            /// Initializes a transaction scope.
            let beginTransaction (mzReader:IMzIODataReader) =
                mzReader.BeginTransaction()

            /// Opens a connection.
            let openConnection (mzReader: IMzIODataReader) =
                match mzReader with
                | :? MzIO.MzSQL.MzSQL as r -> r.Connection.Open()
                | _ -> ()

        module Processing =
            
            /// Changes the unit for ScanTime (formerly: RetentionTime) of the MassSpectrum to minutes
            let changeScanTimeToMinutes (massSpectrum: MassSpectrum) =
                let newScanList = new ScanList()
                let scans =  
                    massSpectrum.Scans.GetProperties false
                    |> Array.ofSeq
                    |> Array.map (fun scan -> 
                        match scan.Value with
                        | :? Scan -> 
                            let s = (scan.Value :?> Scan)
                            let rt = s.TryGetValue(PSIMS_Scan.ScanStartTime)
                            match rt with
                            | Some t -> 
                                let oldParam = t :?> IParamBase<IConvertible>
                                let oldParamValue =
                                    Convert.ToDouble((tryGetValue oldParam).Value)
                                let oldParamUnit =
                                    (tryGetCvUnitAccession oldParam).Value
                                match oldParamUnit with
                                | "UO:0000010" ->
                                    let newParam =
                                        let timeInMin = oldParamValue / 60.
                                        let cvParam = new CvParam<IConvertible>(PSIMS_Scan.ScanStartTime, ParamValue.WithCvUnitAccession((timeInMin :> IConvertible), "UO:0000031"))
                                        cvParam
                                    s.RemoveItem(PSIMS_Scan.ScanStartTime)
                                    s.AddCvParam(newParam)
                                    newScanList.Add(Guid.NewGuid().ToString(),s)
                                | "UO:0000031" -> newScanList.Add(Guid.NewGuid().ToString(),s)
                                | "UO:0000032" ->
                                    let newParam =
                                        let timeInMin = oldParamValue * 60.
                                        let cvParam = new CvParam<IConvertible>(PSIMS_Scan.ScanStartTime, ParamValue.WithCvUnitAccession((timeInMin :> IConvertible), "UO:0000031"))
                                        cvParam
                                    s.RemoveItem(PSIMS_Scan.ScanStartTime)
                                    s.AddCvParam(newParam)
                                    newScanList.Add(Guid.NewGuid().ToString(),s)
                                | _ -> failwith "Unknown Time Unit in Scans"

                            | None -> newScanList.Add(Guid.NewGuid().ToString(),s)
                        | :? UserParam<IConvertible> ->
                            newScanList.AddUserParam(scan.Value :?> UserParam<IConvertible>)
                        | :? CvParam<IConvertible> ->
                            newScanList.AddCvParam(scan.Value :?> CvParam<IConvertible>)
                        | _ -> failwith "unexpected input type"
                    )
                massSpectrum.Scans <- newScanList
                massSpectrum


        module Peaks = 

            ///
            let unzipIMzliteArray (a:IMzIOArray<Peak1D>) = 
                let mzData = Array.zeroCreate a.Length
                let intensityData = Array.zeroCreate a.Length
                for i = 0 to a.Length-1 do 
                    let peak = a.[i]
                    mzData.[i] <- peak.Mz
                    intensityData.[i] <- peak.Intensity
                mzData,intensityData

    module InputPaths =
        
        open FSharpAux

        let getRelativePath (reference: string) (path: string) =
            Path.Combine(reference, path)
        
        let parsePath (getFiles: string -> string[]) fileOrDirectoryPath =
            if File.Exists fileOrDirectoryPath then
                [|fileOrDirectoryPath|]
            elif Directory.Exists fileOrDirectoryPath then
                let fps = getFiles fileOrDirectoryPath
                fps
            else 
                [||]

        let parsePaths (getFiles: string -> string[]) (fileOrDirectoryPaths:seq<string>) =
            fileOrDirectoryPaths
            |> Seq.collect (parsePath getFiles)

#if !NETSTANDARD2_0
    /// Runs the files of a tool in child processes of the tool, one process per file.
    module FileParallelism =

        open System.Diagnostics

        /// Starts this tool once per child with the child's arguments, at most c at a time, and waits for all of them.
        /// The children write to the console of this process. Fails after the last child when any of them failed.
        /// The first value of a child names it in the message.
        let runFiles (c: int) (children: (string * string[])[]) =
            let processPath = Environment.ProcessPath
            // a tool run through the dotnet host (local tool, dotnet <dll>) is started again through the host with its dll
            let host =
                if String.Equals(Path.GetFileNameWithoutExtension processPath, "dotnet", StringComparison.OrdinalIgnoreCase) then
                    [| Reflection.Assembly.GetEntryAssembly().Location |]
                else [||]
            let run (name: string, arguments: string[]) =
                async {
                    let startInfo = ProcessStartInfo(processPath, UseShellExecute = false)
                    for argument in Array.append host arguments do startInfo.ArgumentList.Add argument
                    use child = Process.Start startInfo
                    do! child.WaitForExitAsync() |> Async.AwaitTask
                    return if child.ExitCode = 0 then None else Some (sprintf "%s (exit code %i)" name child.ExitCode)
                }
            let failed =
                Async.Parallel(Array.map run children, maxDegreeOfParallelism = c)
                |> Async.RunSynchronously
                |> Array.choose id
            if failed.Length > 0 then
                failwithf "%i of %i files failed, their errors are in the log file of the tool: %s" failed.Length children.Length (String.Join(", ", failed))
#endif

    /// The header of a tab separated file that is read with a row record.
    module TableHeader =

        /// The column names of the row record, which are its field names.
        let columnNames<'Row> =
            Reflection.FSharpType.GetRecordFields(typeof<'Row>)
            |> Array.map (fun field -> field.Name)

        /// The column names in the first line of the file.
        let read (path: string) =
            use reader = new StreamReader(path)
            match reader.ReadLine() with
            | null -> [||]
            | line -> line.TrimEnd('\r').Split('\t')

        /// Fails when the header is not the columns of the row record in their order, which reading by position needs.
        /// The description of the file type goes into the message.
        let checkLayout<'Row> (description: string) (path: string) =
            let expected = columnNames<'Row>
            let header = read path
            if header <> expected then
                failwithf
                    "%s does not have the column layout of %s. Missing columns: [%s]. Unexpected columns: [%s]. Expected in this order: [%s]."
                    path
                    description
                    (String.Join(", ", expected |> Array.except header))
                    (String.Join(", ", header |> Array.except expected))
                    (String.Join(", ", expected))

        /// Fails when the header lacks a column of the row record. Reading by column names fills a missing column with a default value.
        /// The description of the file type goes into the message.
        let checkColumns<'Row> (description: string) (path: string) =
            let missing = columnNames<'Row> |> Array.except (read path)
            if missing.Length > 0 then
                failwithf "%s lacks columns of %s. Missing columns: [%s]." path description (String.Join(", ", missing))

    module Zipping =
    
        open System.IO
        open System.IO.Compression

        let zipDirectory (globPattern) (logger: NLog.Logger) (directoryName: string) =
            let files = Directory.GetFiles(directoryName, globPattern)
            try
                use ms = new MemoryStream()
                (
                    use archive = new ZipArchive(ms, ZipArchiveMode.Create)
                    files
                    |> Array.iter (fun fileName ->
                        let data = File.ReadAllBytes fileName
                        let entry = archive.CreateEntry(Path.GetFileName fileName)
                        use entryStream = entry.Open()
                        use bw = new BinaryWriter(entryStream)
                        bw.Write(data)
                    )
                )
                Ok (ms.ToArray())
            with e ->
                Error <| logger.Trace (sprintf "Cannot zip stream %s: %s" directoryName e.Message)

        let saveZippedDirectory path (logger: NLog.Logger) fileName (data: byte []) =
            try
                let path = Path.Combine(path, fileName + ".zip")
                if File.Exists path then
                    use fs = File.Open(Path.Combine(path), FileMode.Append)
                    fs.Write(data, 0, data.Length)
                    Ok ()
                else
                    use fs = File.Open(Path.Combine(path), FileMode.OpenOrCreate)
                    fs.Write(data, 0, data.Length)
                    Ok ()
            with e ->
                Error <| logger.Trace (sprintf "Cannot save directory %s: %s" fileName e.Message)

    module Charts =

        open Plotly.NET

        /// Compares by reference.
        type private ReferenceComparer() =
            interface System.Collections.IEqualityComparer with
                member _.Equals(a: obj, b: obj) = obj.ReferenceEquals(a, b)
                member _.GetHashCode(a: obj) = System.Runtime.CompilerServices.RuntimeHelpers.GetHashCode a

        /// Makes the JSON serialization of Plotly.NET charts compare objects by reference.
        /// Newtonsoft.Json compares each serialized object with the objects on its serialization path to detect loops, and the DynamicObj equality of Plotly.NET objects hashes the whole object by reflection, which makes saving charts slow.
        /// Plotly.NET serializes with ReferenceLoopHandling.Serialize, so the comparison never changes the output.
        let useReferenceEqualityForJson () =
            Globals.JSON_CONFIG.EqualityComparer <- ReferenceComparer()
