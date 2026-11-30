/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Yap168ReadSplitter;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete native cemba_data1.6.8 read-splitting cohorts; no upstream process. */
public final class Yap168ReadSplitCli {
    private Yap168ReadSplitCli() { }
    static final String PROFILE="CEMBA_DATA_1_6_8_SPLIT_FASTQ_DNAIO_1_2_2";
    static final String ACTION="FAIL2/exit2 means no complete read-splitting cohort. Read FAILURE.json, WARNINGS.md and retained original/captured inputs and partial outputs; correct data or explicit capacity and use a NEW output directory. Every declared input is required; no prefix is admitted. This pure Java operation installs/downloads/runs no external tool. It implements only cemba_data1.6.8 split_fastq_reads for complete unwrapped ASCII FASTQ, plain or gzip. Suffixes follow the entire source header; all original bytes are retained. Python-style signed slicing, overlapping fragments, source short-read omissions and middle-minimum behavior are literal. This does not map reads, deduplicate BAMs, call contacts/ALLC, infer assay QC or reproduce the full YAP pipeline or a paper. Input/output byte, record and cooperative wall limits are explicit; they do not establish hard heap or immediate interruption guarantees. Saved hashes are integrity records, not execution authentication.";
    private record Item(String id,Path source,Yap168ReadSplitter.Parameters parameters,boolean gzip) { }
    private record Captured(Path source,Identity original,Path copy) { }
    private static void emit(PrintStream stream,String value){stream.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    static int run(String[] args,PrintStream out,PrintStream err) {
        Path root=null;
        try {
            if(args.length==0||Arrays.equals(args,new String[]{"--help"})) {
                emit(out,"YAP1.6.8 native read splitting in development\njava -cp omicsmatic.jar org.jlinalg.cli.Yap168ReadSplitCli --request REQUEST.json --out NEW_DIRECTORY\n--example prints an explicit request without analysis\n\n"+ACTION);return 0;
            }
            if(Arrays.equals(args,new String[]{"--example"})){emit(out,NextflowJson.json(example()));return 0;}
            if(args.length!=4||!args[0].equals("--request")||!args[2].equals("--out"))throw new IOException("Require --request REQUEST.json --out NEW_DIRECTORY");
            Path request=Path.of(args[1]).toAbsolutePath().normalize(),candidate=Path.of(args[3]).toAbsolutePath().normalize();
            if(candidate.getParent()==null||!candidate.getParent().toRealPath().equals(candidate.getParent()))throw new IOException("Require NEW output with existing canonical parent");
            root=candidate.getFileSystem().supportedFileAttributeViews().contains("posix")?Files.createDirectory(candidate,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------"))):Files.createDirectory(candidate);
            execute(request,root);emit(out,"Complete declared native read-splitting cohort passed: "+root+"\n"+ACTION);return out.checkError()?2:0;
        }catch(Exception|LinkageError failure) {
            if(root!=null&&Files.isDirectory(root))try {
                writeJson(root.resolve("FAILURE.json"),Map.of("status","FAIL2","cause",failure.toString(),"required_action",ACTION,"complete_cohort",false));
                Files.writeString(root.resolve("WARNINGS.md"),"FAIL2 - NO COMPLETE READ-SPLITTING RESULT\n\n"+failure+"\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            }catch(Exception reporting){failure.addSuppressed(reporting);}
            emit(err,"FAIL2 - NO COMPLETE READ-SPLITTING RESULT: "+failure+"\n"+ACTION);return 2;
        }
    }
    private static Captured capture(Path source,Path target,long maximum,Runnable check)throws IOException {
        Identity before=identity(source,maximum,check);Files.copy(source,target);
        if(!before.equals(identity(source,maximum,check))||!before.pin().equals(pin(target,maximum,check)))throw new IOException("Original whole input changed during capture");return new Captured(source,before,target);
    }
    private static long signed(Object value)throws IOException {
        if(!(value instanceof Number))throw new IOException("Require a JSON integer source slicing parameter");
        String token=value.toString();if(!token.matches("-?(0|[1-9][0-9]*)"))throw new IOException("Require an explicit signed int64 source slicing parameter");
        try{return Long.parseLong(token);}catch(NumberFormatException invalid){throw new IOException("Source slicing parameter exceeds explicit int64 profile capacity",invalid);}
    }
    private static boolean bool(Object value)throws IOException {if(!(value instanceof Boolean b))throw new IOException("Require explicit boolean gzip_output");return b;}
    private static void execute(Path original,Path root)throws IOException {
        Captured request=capture(original,root.resolve("request.json"),5000000,()->{});var metadata=object(json(request.copy,5000000));
        keys(metadata,"schema_version","profile","inputs","limits");integer(metadata.get("schema_version"),1,1);if(!text(metadata.get("profile")).equals(PROFILE))throw new IOException("Require the exact source read-splitting profile");
        var l=object(metadata.get("limits"));keys(l,"cohort_wall_ms","input_files","reads_per_input","records_per_output","file_bytes","decoded_input_bytes","decoded_output_bytes","total_input_bytes","total_decoded_output_bytes","record_characters");
        long wall=integer(l.get("cohort_wall_ms"),1,604800000),files=integer(l.get("input_files"),1,10000),reads=integer(l.get("reads_per_input"),0,Long.MAX_VALUE),records=integer(l.get("records_per_output"),0,Long.MAX_VALUE),fileBytes=integer(l.get("file_bytes"),1,1000000000000L),decodedInput=integer(l.get("decoded_input_bytes"),0,1000000000000L),decodedOutput=integer(l.get("decoded_output_bytes"),0,1000000000000L),totalInput=integer(l.get("total_input_bytes"),1,1000000000000L),totalOutput=integer(l.get("total_decoded_output_bytes"),0,1000000000000L);
        int characters=(int)integer(l.get("record_characters"),1,100000000);long started=System.nanoTime();
        Runnable check=()->{if(Thread.currentThread().isInterrupted()||(System.nanoTime()-started)/1000000>=wall)throw new java.util.concurrent.CancellationException("Whole read-splitting cohort exceeded wall/cancellation capacity; no prefix admitted");};
        var inputs=new ArrayList<Item>();var names=new HashSet<String>();
        for(Object value:list(metadata.get("inputs"))) {
            var row=object(value);keys(row,"id","path","trim_b","size_l","size_r","size_m","gzip_output");String id=BismarkMappingRequest.label(row.get("id"));
            if(!names.add(id))throw new IOException("Duplicate literal read-splitting input ID");if(inputs.size()==files)throw new IOException("Entire input list exceeds explicit file capacity");
            inputs.add(new Item(id,BismarkMappingRequest.path(row.get("path")),new Yap168ReadSplitter.Parameters(signed(row.get("trim_b")),signed(row.get("size_l")),signed(row.get("size_r")),signed(row.get("size_m"))),bool(row.get("gzip_output"))));
        }
        if(inputs.isEmpty())throw new IOException("Require the complete nonempty input-file cohort");
        var captured=new ArrayList<Captured>();captured.add(request);var copies=new ArrayList<Path>();long capturedBytes=request.original.pin().bytes();Path inputRoot=Files.createDirectory(root.resolve("inputs")),outputRoot=Files.createDirectory(root.resolve("outputs"));
        for(int i=0;i<inputs.size();i++) {
            Item item=inputs.get(i);Captured copied=capture(item.source,inputRoot.resolve(String.format(Locale.ROOT,"%06d.fastq",i+1)),Math.min(fileBytes,totalInput-capturedBytes),check);
            capturedBytes=Math.addExact(capturedBytes,copied.original.pin().bytes());captured.add(copied);copies.add(copied.copy);
        }
        var results=new ArrayList<Object>();var warnings=new ArrayList<String>();long emittedBytes=0;
        for(int i=0;i<inputs.size();i++) {
            check.run();var item=inputs.get(i);Path target=outputRoot.resolve(String.format(Locale.ROOT,"%06d.fastq%s",i+1,item.gzip?".gz":""));
            var limits=new Yap168ReadSplitter.Limits(reads,decodedInput,records,Math.min(decodedOutput,totalOutput-emittedBytes),characters);
            Yap168ReadSplitter.Summary summary;
            try{summary=Yap168ReadSplitter.split(copies.get(i),target,item.gzip,item.parameters,limits,check);}
            catch(IOException|RuntimeException failure){throw new IOException("Original input '"+item.id+"' failed read splitting: "+failure,failure);}
            emittedBytes=Math.addExact(emittedBytes,summary.decodedOutputBytes());Pin outputPin=pin(target,fileBytes,check);
            results.add(Map.of("id",item.id,"output",root.relativize(target).toString().replace('\\','/'),"output_pin",outputPin,"parameters",Map.of("trim_b",item.parameters.trimBoth(),"size_l",item.parameters.left(),"size_r",item.parameters.right(),"size_m",item.parameters.middleMinimum()),"summary",summary(summary)));
            if(summary.headersWithBlanks()>0)warnings.add(item.id+": "+summary.headersWithBlanks()+" full headers contain blanks. Original suffixes follow the entire header, including comments; downstream tools may use only its first token. No suffix/header relocation is performed.");
            if(summary.emptyFragments()>0)warnings.add(item.id+": source signed slicing emitted "+summary.emptyFragments()+" empty fragments; all were retained. Inspect the supplied source parameters before downstream analysis.");
            if(summary.emittedRecords()==0)warnings.add(item.id+": zero emitted fragments are a source computation result, not biological absence or successful assay QC.");
        }
        var provenance=new ArrayList<Object>();
        for(var item:captured) {
            if(!item.original.equals(identity(item.source,item.original.pin().bytes(),check))||!item.original.pin().equals(pin(item.copy,item.original.pin().bytes(),check)))throw new IOException("Original/captured read-splitting cohort changed");
            provenance.add(Map.of("original_path",item.source.toString(),"captured",root.relativize(item.copy).toString().replace('\\','/'),"pin",item.original.pin()));
        }
        check.run();writeJson(root.resolve("INPUTS.json"),provenance);writeJson(root.resolve("RESULTS.json"),results);
        Files.writeString(root.resolve("WARNINGS.md"),"NATIVE YAP1.6.8 READ SPLITTING: WARNINGS AND REQUIRED ACTION\n\n"+ACTION+"\n\n"+String.join("\n",warnings)+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("COMPLETED.json"),Map.of("status","COMPLETE_NATIVE_YAP168_READ_SPLITTING_COHORT","profile",PROFILE,"input_files",inputs.size(),"decoded_output_bytes",emittedBytes,"upstream_process_executed",false,"full_YAP_pipeline_qualified",false,"whole_goal_complete",false));
    }
    private static Map<String,Object> summary(Yap168ReadSplitter.Summary s) {
        return Map.of("input_reads",s.inputReads(),"input_bases",s.inputBases(),"after_trim_bases",s.afterTrimBases(),"source_skipped_short_reads",s.skippedShortReads(),"emitted_records",s.emittedRecords(),"emitted_bases",s.emittedBases(),"empty_fragments",s.emptyFragments(),"headers_with_blanks",s.headersWithBlanks(),"decoded_input_bytes",s.decodedInputBytes(),"decoded_output_bytes",s.decodedOutputBytes());
    }
    private static Map<String,Object> example() {
        return Map.of("schema_version",1,"profile",PROFILE,"inputs",List.of(Map.of("id","declared-cell-R1-unmapped","path","/data/complete-original-unmapped-R1.fq.gz","trim_b",5,"size_l",40,"size_r",40,"size_m",30,"gzip_output",true)),"limits",Map.of("cohort_wall_ms",600000,"input_files",1000,"reads_per_input",1000000000,"records_per_output",3000000000L,"file_bytes",100000000000L,"decoded_input_bytes",100000000000L,"decoded_output_bytes",300000000000L,"total_input_bytes",500000000000L,"total_decoded_output_bytes",900000000000L,"record_characters",1000000));
    }
}
