/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import org.jlinalg.sequence.StarSoloCounts;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.cli.StarSoloIo.*;

/** Complete original matrices, index identifiers, source summaries and optional SAM/BAM structure. */
final class StarSoloOutputAudit {
    private StarSoloOutputAudit() { }
    static Map<String,Object> run(StarSoloRequest.Request request,Path root,Path newAudit,Path ownedRoot,long fragments,Map<String,Long> dictionary,Runnable cancellation)throws IOException {
        Files.createDirectory(newAudit);var budget=new Budget(ownedRoot,request.capacity().workspaceBytes());
        Path solo=directory(root.resolve("source/Solo.out"));var expected=new TreeSet<>(request.features());var actual=new TreeSet<String>();
        try(var paths=Files.list(solo)){for(Path path:paths.toList())if(Files.isDirectory(path,LinkOption.NOFOLLOW_LINKS))actual.add(path.getFileName().toString());}
        if(!actual.equals(expected))throw new IOException("Original complete selected STARsolo feature population differs");
        List<List<String>> genes=genes(root.resolve("index-metadata/geneInfo.tab"),request.capacity(),cancellation);
        List<String> whitelist=null;if(request.whitelist()!=null){
            var projected=StarSoloInputAudit.whitelist(root.resolve("staged-inputs/whitelist.txt"),request.geometry().cbLength(),request.whitelistPolicy(),newAudit.resolve("whitelist-recomputed.jsonl"),request.capacity(),budget,cancellation);
            whitelist=projected.projected();if(Files.mismatch(newAudit.resolve("whitelist-recomputed.jsonl"),root.resolve("input-audit/whitelist.jsonl"))!=-1)throw new IOException("Whole original whitelist ledger/source projection differs");
        }
        var features=new TreeMap<String,Object>();for(String feature:expected){
            Path source=directory(solo.resolve(feature)),raw=directory(source.resolve("raw")),filtered=source.resolve("filtered");
            if(request.cellFilter().equals("None")){if(Files.exists(filtered,LinkOption.NOFOLLOW_LINKS))throw new IOException("Unexpected source filtered output with explicit None cell calling");filtered=null;}else directory(filtered);
            Path inspectRaw=raw,inspectFiltered=filtered;
            if(feature.equals("SJ")){
                Path views=Files.createDirectory(newAudit.resolve("SJ-original-byte-views"));inspectRaw=sjView(root,raw,Files.createDirectory(views.resolve("raw")),request,budget,cancellation);
                if(filtered!=null)inspectFiltered=sjView(root,filtered,Files.createDirectory(views.resolve("filtered")),request,budget,cancellation);
            }
            var audit=StarSoloCounts.inspect(inspectRaw,inspectFiltered,newAudit.resolve("sort-"+feature),request.capacity().matrices(),cancellation);
            if(!feature.equals("SJ")){
                if(audit.features().fields().size()!=genes.size())throw new IOException("Complete original gene population differs from annotated index");
                for(int i=0;i<genes.size();i++){
                    var row=audit.features().fields().get(i);var gene=genes.get(i);String sourceName=gene.get(1).isEmpty()?gene.get(0):gene.get(1);
                    if(row.size()!=3||!row.get(0).equals(gene.get(0))||!row.get(1).equals(sourceName)||!row.get(2).equals("Gene Expression"))throw new IOException("Original gene ID/symbol/order or declared source feature field differs; duplicate symbols are not merged");
                }
            }
            if(whitelist!=null&&!audit.barcodes().originalRows().equals(whitelist))throw new IOException("Complete source barcode columns differ from original whitelist's explicitly recorded upstream projection");
            Set<String> matrices=new TreeSet<>();if(feature.equals("Velocyto"))matrices.addAll(List.of("spliced.mtx","unspliced.mtx","ambiguous.mtx"));else {
                matrices.add("matrix.mtx");if(!feature.equals("SJ"))for(String method:strings(request.scientific().get("multimappers")))if(!method.equals("Unique"))matrices.add("UniqueAndMult-"+method+".mtx");
            }
            if(!audit.matrices().keySet().equals(matrices))throw new IOException("Missing/extra original matrix quantifiers for explicit complete feature selection");
            var report=new LinkedHashMap<String,Object>();report.put("features",table(audit.features()));report.put("barcodes",table(audit.barcodes()));report.put("filtered_features",audit.filteredFeatures()==null?null:table(audit.filteredFeatures()));report.put("filtered_barcodes",audit.filteredBarcodes()==null?null:table(audit.filteredBarcodes()));
            var numeric=new TreeMap<String,Object>();for(var item:audit.matrices().entrySet()){
                var value=item.getValue();var row=new LinkedHashMap<String,Object>();row.put("raw",matrix(value.raw()));row.put("filtered",value.filtered()==null?null:matrix(value.filtered()));row.put("all_filtered_values_equal_raw",value.allFilteredValuesEqualRaw());numeric.put(item.getKey(),row);
            }
            report.put("matrices",numeric);report.put("source_summary",summary(source.resolve("Summary.csv"),fragments,request.capacity(),cancellation));report.put("original_files_unchanged",audit.originalFilesUnchanged());report.put("temporary_sorts_removed",audit.temporarySortsRemoved());features.put(feature,report);
        }
        var result=new LinkedHashMap<String,Object>();result.put("version",StarSoloRequest.VERSION);result.put("complete_fragments",fragments);result.put("features",features);result.put("alignment",alignment(root,request,dictionary,cancellation));result.put("cell_calling",Map.of("mode",request.cellFilter(),"source_rank_and_ties_preserved",true,"exact_requested_cell_cardinality_guaranteed",false));
        result.put("all_selected_source_matrices_audited",true);result.put("whole_paper_reproduced",false);result.put("whole_goal_complete",false);json(newAudit.resolve("COMPLETED.json"),result,budget);return result;
    }
    private static Path sjView(Path root,Path source,Path view,StarSoloRequest.Request request,Budget budget,Runnable cancellation)throws IOException {
        try(var entries=Files.list(source)){for(Path path:entries.toList()){
            cancellation.run();Path file=path;
            if(Files.isSymbolicLink(path)){
                if(!path.getFileName().toString().equals("features.tsv")||!path.toRealPath().equals(root.resolve("source/SJ.out.tab")))throw new IOException("Unexpected STARsolo SJ source link; only original owned complete SJ.out.tab is admitted");file=path.toRealPath();
            }
            Pin expected=pin(file,request.capacity().fileBytes(),cancellation);if(!copyOwned(file,view.resolve(path.getFileName()),request.capacity(),budget,cancellation).equals(expected))throw new IOException("Original complete SJ audit-view bytes differ");
        }}return view;
    }
    static List<List<String>> genes(Path file,StarSoloRequest.Capacity limits,Runnable cancellation)throws IOException {
        var genes=new ArrayList<List<String>>();var ids=new HashSet<String>();try(var lines=new Lines(file,limits.lineBytes(),limits.fileBytes(),cancellation)){
            byte[] first=lines.next();if(first==null)throw new IOException("Missing whole index gene metadata");long count=unsigned(utf8Strict(first),limits.axisEntries());
            for(byte[] raw=lines.next();raw!=null;raw=lines.next()){
                var fields=List.of(utf8Strict(raw).split("\\t",-1));if(fields.size()!=3||fields.get(0).isEmpty()||!ids.add(fields.get(0))||genes.size()>=count)throw new IOException("Original complete gene metadata structure/identity differs");genes.add(fields);
            }
            if(genes.size()!=count)throw new IOException("Missing original index gene rows");
        }return genes;
    }
    private static long unsigned(String text,long maximum)throws IOException {try{if(!text.matches("0|[1-9][0-9]*"))throw new NumberFormatException();long value=Long.parseLong(text);if(value>maximum)throw new NumberFormatException();return value;}catch(NumberFormatException invalid){throw new IOException("Invalid whole original nonnegative integer/capacity",invalid);}}
    private static Map<String,Object> table(StarSoloCounts.Table value){return Map.of("file",pinMap(value.file()),"original_rows",value.originalRows(),"fields",value.fields());}
    private static Map<String,Object> matrix(StarSoloCounts.Matrix m){var result=new LinkedHashMap<String,Object>();result.put("file",pinMap(m.file()));result.put("rows",m.rows());result.put("columns",m.columns());result.put("stored_entries",m.storedEntries());result.put("explicit_zero_entries",m.explicitZeroEntries());result.put("nonzero_entries",m.nonzeroEntries());result.put("total",m.total());result.put("row_totals",m.rowTotals());result.put("column_totals",m.columnTotals());result.put("complete_numerical_sha256",m.completeNumericalSha256());return result;}
    private static Map<String,Object> summary(Path file,long fragments,StarSoloRequest.Capacity limits,Runnable cancellation)throws IOException {
        var rows=new LinkedHashMap<String,Object>();var unassessable=new LinkedHashMap<String,Object>();try(var input=new Lines(file,limits.lineBytes(),limits.fileBytes(),cancellation)){
            for(byte[] raw=input.next();raw!=null;raw=input.next()){
                String line=utf8Strict(raw);int comma=line.indexOf(',');if(comma<1||line.indexOf(',',comma+1)>=0||rows.size()>=limits.axisEntries()||rows.put(line.substring(0,comma),line.substring(comma+1))!=null)throw new IOException("Unexpected original source Summary.csv structure");
                String original=line.substring(comma+1);if(Set.of("nan","-nan","+nan","inf","-inf","+inf","infinity","-infinity","+infinity","na").contains(original.toLowerCase(Locale.ROOT)))unassessable.put(line.substring(0,comma),original);
            }
        }
        if(unsigned(text(rows.get("Number of Reads")),limits.fragments())!=fragments)throw new IOException("Source summary does not account for all complete original FASTQ fragments");
        return Map.of("file",pinMap(pin(file,limits.fileBytes(),cancellation)),"literal_values",rows,"unassessable_nonfinite_metrics",unassessable,"nonnumeric_values_replaced",false);
    }
    private static Map<String,Object> alignment(Path root,StarSoloRequest.Request request,Map<String,Long> dictionary,Runnable cancellation)throws IOException {
        String format=text(object(request.scientific().get("alignment")).get("format"));if(format.equals("None"))return Map.of("retained",false,"missing_alignment_interpreted_as_negative_evidence",false);
        String name=switch(format){case "SAM"->"Aligned.out.sam";case "BAM_Unsorted"->"Aligned.out.bam";default->"Aligned.sortedByCoord.out.bam";};Path file=root.resolve("source").resolve(name);
        State before=state(file,request.capacity().fileBytes());long records=0,mapped=0,secondary=0,supplementary=0,missingWasp=0;var wasp=new TreeMap<String,Long>();
        try(var input=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).open(file)){
            var actual=new LinkedHashMap<String,Long>();for(var sequence:input.getFileHeader().getSequenceDictionary().getSequences())if(actual.put(sequence.getSequenceName(),(long)sequence.getSequenceLength())!=null)throw new IOException("Duplicate original SAM/BAM contig");
            if(!new ArrayList<>(actual.entrySet()).equals(new ArrayList<>(dictionary.entrySet())))throw new IOException("Original complete SAM/BAM dictionary differs from trusted index");
            for(var record:input){
                cancellation.run();records=Math.addExact(records,1);if(!record.getReadUnmappedFlag())mapped++;if(record.isSecondaryAlignment())secondary++;if(record.getSupplementaryAlignmentFlag())supplementary++;
                Object tag=record.getAttribute("vW");if(tag==null)missingWasp++;else {String value=tag.toString();wasp.merge(value,1L,Math::addExact);if(wasp.size()>request.capacity().axisEntries())throw new IOException("Complete original WASP tag population exceeds capacity");}
            }
        }catch(SAMException invalid){throw new IOException("Original whole SAM/BAM structural validation failed; no rewritten alignment admitted",invalid);}
        before.verify(file);return Map.of("retained",true,"member","source/"+name,"file",pinMap(pin(file,request.capacity().fileBytes(),cancellation)),"records",records,"mapped_records",mapped,"secondary_records",secondary,"supplementary_records",supplementary,"records_without_vW",missingWasp,"literal_vW_counts",wasp,"wasp_or_duplicate_filter_automatically_applied",false);
    }
}
