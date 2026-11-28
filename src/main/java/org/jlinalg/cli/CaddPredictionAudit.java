/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.jlinalg.genetics.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete captured-matrix and output audit; source execution, inputs, runtime and reference admission are separate. */
final class CaddPredictionAudit {
    private CaddPredictionAudit() { }
    record Limits(long fileBytes,long rows,long featureValues,long sourceCharacters,long outputBytes,
                  CaddConsequenceHierarchy.Limits hierarchy,CaddPredictAllJoin.Limits join) {
        Limits {if(fileBytes<1||rows<1||featureValues<1||sourceCharacters<1||outputBytes<1)throw new IllegalArgumentException("Positive complete CADD evidence capacities required");Objects.requireNonNull(hierarchy);Objects.requireNonNull(join);}
    }
    private static final Set<String> EXPORT_FILES=Set.of("model-parameters.json","source-input-f32.bin","source-scaled-f32.bin","source-raw-f64.bin","source-raw-tokens.txt");
    static Map<String,Object> run(Path captures,Path scratch,String assembly,boolean annotations,Limits limits,Runnable cancellation)throws IOException {
        directory(captures);scratch=scratch.toAbsolutePath().normalize();directory(scratch.getParent());
        if(scratch.startsWith(captures)||captures.startsWith(scratch))throw new IOException("Fresh native audit scratch must be disjoint from the retained complete captures");
        var spec=CaddPredictionProfiles.assembly(assembly);int features=(int)integer(spec.get("features"),1,10000),columns=(int)integer(spec.get("annotation_columns"),1,10000);
        Path export=directory(captures.resolve("export"));checkExportPopulation(export);var before=new TreeMap<String,Pin>();
        for(String name:List.of("annotation.tsv.gz","imputed.csv.gz","novel.tsv","final.tsv.gz","prescored.tsv","conversion.txt"))before.put(name,pin(captures.resolve(name),limits.fileBytes(),cancellation));
        before.put("export/COMPLETED.json",pin(export.resolve("COMPLETED.json"),1048576,cancellation));
        var receipt=object(json(export.resolve("COMPLETED.json"),1048576));
        if(!"COMPLETE_ORIGINAL_SCORING_EVIDENCE_EXPORT_ONLY".equals(receipt.get("status"))||!assembly.equals(receipt.get("assembly"))
                ||!Boolean.TRUE.equals(receipt.get("entire_model_and_matrix"))||integer(receipt.get("features"),1,10000)!=features
                ||integer(receipt.get("source_chunksize"),1,1000000)!=100000||!"1.16.2".equals(receipt.get("numpy"))||!"0.24.2".equals(receipt.get("pandas")))
            throw new IOException("Complete original CADD model export/parser identity differs");
        long rows=integer(receipt.get("rows"),0,limits.rows());var files=object(receipt.get("files"));if(!files.keySet().equals(EXPORT_FILES))throw new IOException("Complete exported CADD matrix population differs");
        for(String name:EXPORT_FILES){Pin actual=pin(export.resolve(name),limits.fileBytes(),cancellation);if(!actual.equals(fingerprint(files.get(name),limits.fileBytes())))throw new IOException("Changed complete CADD model evidence: "+name);before.put("export/"+name,actual);}
        var inputs=object(receipt.get("inputs_before_after"));
        if(!before.get("imputed.csv.gz").equals(fingerprint(inputs.get("imputed"),limits.fileBytes()))||!fingerprint(inputs.get("model"),1000000000L).equals(fingerprint(spec.get("model_pin"),1000000000L))
                ||!before.get("conversion.txt").equals(CaddPredictionProfiles.sourceFiles().get(text(spec.get("conversion_path")))))
            throw new IOException("Original complete imputed input/model/calibration source binding differs");
        var model=CaddPredictionProfiles.model(export.resolve("model-parameters.json"),assembly);
        Files.createDirectory(scratch);
        try {
            CaddModelEvidence.Statistics matrix;Path nativeTokens=scratch.resolve("native-model-raw-tokens.txt");long[] nativeTokenBytes={0};
            try(var input=Files.newInputStream(export.resolve("source-input-f32.bin"));var scaled=Files.newInputStream(export.resolve("source-scaled-f32.bin"));var raw=Files.newInputStream(export.resolve("source-raw-f64.bin"));
                var tokens=Files.newBufferedReader(export.resolve("source-raw-tokens.txt"),StandardCharsets.US_ASCII);var nativeWriter=Files.newBufferedWriter(nativeTokens,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW)){
                matrix=CaddModelEvidence.audit(model,input,scaled,raw,rows,new CaddModelEvidence.Limits(limits.rows(),limits.featureValues(),features),(ordinal,value,prediction)->{
                    cancellation.run();String token=rawToken(tokens);double parsed;
                    try{if(token==null)throw new NumberFormatException("missing token");parsed=Double.parseDouble(token);}catch(NumberFormatException invalid){throw new IOException("Invalid original complete raw-score token at row "+ordinal,invalid);}
                    if(Double.doubleToRawLongBits(parsed)!=Double.doubleToRawLongBits(value))throw new IOException("Original serialized CADD token does not round-trip to its complete source FP64 evidence at row "+ordinal);
                    String nativeToken=Double.toString(prediction.rawScore());nativeTokenBytes[0]=Math.addExact(nativeTokenBytes[0],nativeToken.length()+1L);
                    if(nativeTokenBytes[0]>limits.fileBytes()||nativeTokenBytes[0]>limits.outputBytes())throw new IOException("Complete native model score-token capacity exceeded; no truncated audit");
                    nativeWriter.write(nativeToken);nativeWriter.write('\n');
                });
                if(rawToken(tokens)!=null)throw new IOException("Extra original raw-score token beyond the complete model population");
            }
            CaddCalibration calibration;try(var reader=Files.newBufferedReader(captures.resolve("conversion.txt"),StandardCharsets.US_ASCII)){calibration=CaddCalibration.read(reader,1000000,100000);}
            Path novel=scratch.resolve("native-novel.tsv");CaddPredictionPostprocessing.Statistics post;
            try(var compressed=new GZIPInputStream(Files.newInputStream(captures.resolve("annotation.tsv.gz")));var annotation=new BufferedReader(new InputStreamReader(compressed,StandardCharsets.ISO_8859_1));
                var tokens=Files.newBufferedReader(export.resolve("source-raw-tokens.txt"),StandardCharsets.US_ASCII);var writer=Files.newBufferedWriter(novel,StandardCharsets.ISO_8859_1,StandardOpenOption.CREATE_NEW)){
                post=CaddPredictionPostprocessing.score(annotation,tokens,calibration,writer,rows,columns,annotations,new CaddPredictionPostprocessing.Limits(limits.sourceCharacters(),limits.outputBytes(),limits.rows(),limits.hierarchy()));
            }
            if(Files.mismatch(novel,captures.resolve("novel.tsv"))!=-1)throw new IOException("A complete original novel-score/header/annotation byte differs from the native reconstruction; retain numerical or source discrepancy, no relaxed comparison");
            Path nativeModelNovel=scratch.resolve("native-model-novel.tsv");CaddPredictionPostprocessing.Statistics nativePost;
            try(var compressed=new GZIPInputStream(Files.newInputStream(captures.resolve("annotation.tsv.gz")));var annotation=new BufferedReader(new InputStreamReader(compressed,StandardCharsets.ISO_8859_1));
                var tokens=Files.newBufferedReader(nativeTokens,StandardCharsets.US_ASCII);var writer=Files.newBufferedWriter(nativeModelNovel,StandardCharsets.ISO_8859_1,StandardOpenOption.CREATE_NEW)){
                nativePost=CaddPredictionPostprocessing.score(annotation,tokens,calibration,writer,rows,columns,annotations,new CaddPredictionPostprocessing.Limits(limits.sourceCharacters(),limits.outputBytes(),limits.rows(),limits.hierarchy()));
            }
            if(Files.mismatch(nativeModelNovel,captures.resolve("novel.tsv"))!=-1)throw new IOException("Independent native model decisions diverge after complete hierarchy/PHRED/six-decimal serialization; retain the numerical ambiguity and admit no complete result");
            String copyright=text(CaddPredictionProfiles.configuration(assembly,annotations).get("copyright_header"));
            var joined=CaddPredictAllJoin.join(novel,captures.resolve("prescored.tsv"),copyright,scratch.resolve("join"),limits.join(),cancellation);
            var bgzf=compareDecompressed(captures.resolve("final.tsv.gz"),joined.plaintext(),limits.outputBytes(),cancellation);
            checkExportPopulation(export);
            for(var item:before.entrySet())if(!item.getValue().equals(pin(captures.resolve(item.getKey()),limits.fileBytes(),cancellation)))throw new IOException("Captured original evidence changed during full native audit: "+item.getKey());
            var report=new LinkedHashMap<String,Object>();report.put("status",rows==0?"PASS_COMPLETE_EMPTY_CAPTURE_AUDIT_NO_BIOLOGICAL_INFERENCE":"PASS_COMPLETE_CAPTURED_MATRIX_AND_EVERY_ORIGINAL_OUTPUT_BYTE");
            report.put("assembly",assembly);report.put("include_annotations",annotations);report.put("matrix",matrixReport(matrix));report.put("postprocessing",postprocessingReport(post));report.put("final_rows",joined.rows());report.put("final_plaintext_bytes",joined.outputBytes());report.put("captures",before);
            report.put("independent_native_model_postprocessing",postprocessingReport(nativePost));report.put("independent_native_model_matches_every_original_reported_field",true);
            report.put("original_bgzf",Map.of("blocks",bgzf.blocks(),"bytes",bgzf.bytes(),"decoded_bytes",bgzf.decodedBytes(),"all_block_crcs_checked",true,"final_canonical_terminator_checked",true));
            report.put("source_execution_runtime_reference_and_input_ledger_admission_separate",true);report.put("authentication",false);report.put("whole_goal_complete",false);
            writeJson(scratch.resolve("COMPLETED.json"),report);return report;
        }catch(IOException|RuntimeException failure){
            try{writeJson(scratch.resolve("FAIL2.json"),Map.of("status","FAIL2_NO_COMPLETE_CAPTURE_AUDIT","error",failure.toString(),"required_action","Retain all original captures and this failed scratch. Resolve the exact model, complete-matrix, numerical, source-output, integrity or capacity cause before a new audit. Never truncate rows/features or relax output comparisons."));}catch(IOException diagnostic){failure.addSuppressed(diagnostic);}throw failure;
        }
    }
    private static void checkExportPopulation(Path root)throws IOException {
        var actual=new HashSet<String>();try(var stream=Files.list(root)){for(var iterator=stream.iterator();iterator.hasNext();){Path p=iterator.next();if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)||!p.toRealPath().equals(p))throw new IOException("Unadmitted captured CADD export member");actual.add(p.getFileName().toString());}}
        var expected=new HashSet<>(EXPORT_FILES);expected.add("COMPLETED.json");if(!actual.equals(expected))throw new IOException("Captured CADD export has missing, failed or undeclared members");
    }
    private static String rawToken(Reader reader)throws IOException {
        var value=new StringBuilder();for(int c;(c=reader.read())!=-1;){if(c=='\n')return value.toString();if(value.length()>=256)throw new IOException("Complete original raw-score token capacity exceeded; no truncated numeric token");value.append((char)c);}return value.isEmpty()?null:value.toString();
    }
    private static Map<String,Object> matrixReport(CaddModelEvidence.Statistics value){
        return Map.of("rows",value.rows(),"feature_values",value.featureValues(),"exact_raw_bit_rows",value.exactRawBitRows(),"bounded_different_raw_bit_rows",value.boundedDifferentRawBitRows(),"maximum_absolute_raw_difference",value.maximumAbsoluteRawDifference(),"maximum_relative_raw_difference",value.maximumRelativeRawDifference(),"maximum_numerical_envelope",value.maximumNumericalEnvelope());
    }
    private static Map<String,Object> postprocessingReport(CaddPredictionPostprocessing.Statistics value){
        var h=value.hierarchy();var hierarchy=Map.of("input_rows",h.inputRows(),"output_rows",h.outputRows(),"consecutive_groups",h.consecutiveGroups(),"header_lines",h.headerLines(),"nonfinite_input_scores",h.nonfiniteInputScores(),"nonfinite_selected_groups",h.nonfiniteSelectedGroups(),"input_characters",h.inputCharacters());
        return Map.of("annotation_rows",value.annotationRows(),"source_header_lines",value.sourceHeaderLines(),"output_rows",value.outputRows(),"collapsed_adjacent_score_rows",value.collapsedAdjacentScoreRows(),"source_characters",value.sourceCharacters(),"output_characters",value.outputCharacters(),"hierarchy",hierarchy);
    }
    private static CaddPredictionBgzf.Statistics compareDecompressed(Path compressed,Path plaintext,long maximum,Runnable cancellation)throws IOException {
        var blocks=CaddPredictionBgzf.scan(compressed,maximum,cancellation);
        try(var source=new BlockCompressedInputStream(compressed.toFile());var nativeOutput=Files.newInputStream(plaintext)){
            source.setCheckCrcs(true);
            byte[] a=new byte[65536],b=new byte[65536];long count=0;
            for(;;){cancellation.run();int n=source.readNBytes(a,0,a.length),m=nativeOutput.readNBytes(b,0,b.length);if(n!=m||!Arrays.equals(a,0,n,b,0,m))throw new IOException("A final original CADD header/order/annotation/score byte differs from the complete native output");count=Math.addExact(count,n);if(count>maximum)throw new IOException("Complete decompressed CADD output byte capacity exceeded; no prefix admission");if(n==0)break;}
            if(count!=blocks.decodedBytes())throw new IOException("Decoded original CADD output does not account for every physical BGZF block");
        }
        return blocks;
    }
}
