/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.LovdVariantsExport.*;

/** Project original observation/transcript links and resolve exact keys within a saved release. */
final class LovdVariants {
    private LovdVariants() {}
    static final Set<String> OPTIONS = Set.of("export","queries","gene","transcript","assembly","genome-class-column","transcript-class-column");
    static final List<String> HEADER = List.of("row","join_status","record_id","dbid","chromosome","assembly","position_g_start","position_g_end",
            "type","allele_code","hgvs_g","genome_effectid","genome_effect_reported","genome_effect_concluded","genome_assertion",
            "vot_record_id","transcript_id","gene","transcript_ncbi","transcript_ensembl","hgvs_c","hgvs_r","hgvs_p","transcript_effectid",
            "transcript_effect_reported","transcript_effect_concluded","transcript_assertion","genome_source_line","transcript_variant_source_line");
    private static final Row ABSENT=new Row(0,Map.of());

    record Variant(Row genome,Row link,Row transcript,String status) {
        String gene() {return transcript.get("geneid");}
        boolean transcriptMatches(String query) {
            return query.isEmpty() || query.equals(transcript.get("id_ncbi")) || query.equals(transcript.get("id_ensembl"));
        }
        String id() {return genome==ABSENT ? link.get("id") : genome.get("id");}
        String key(String kind) throws IOException {
            return switch(kind) {
                case "record_id" -> numericId(id(),genome==ABSENT?link.line():genome.line());
                case "dbid" -> genome.get("VariantOnGenome/DBID");
                case "hgvs_g" -> genome.get("VariantOnGenome/DNA");
                case "hgvs_c" -> link.get("VariantOnTranscript/DNA");
                default -> throw new IOException("Unknown LOVD query namespace "+kind);
            };
        }
        List<String> values(long number,Map<String,String> opts) {
            String ge=genome.get("effectid"), te=link.get("effectid");
            return List.of(Long.toString(number),status,id(),genome.get("VariantOnGenome/DBID"),genome.get("chromosome"),
                    opts.getOrDefault("assembly",""),genome.get("position_g_start"),genome.get("position_g_end"),genome.get("type"),genome.get("allele"),
                    genome.get("VariantOnGenome/DNA"),ge,digit(ge,0),digit(ge,1),genome.get(opts.getOrDefault("genome-class-column","")),
                    link.get("id"),link.get("transcriptid"),gene(),transcript.get("id_ncbi"),transcript.get("id_ensembl"),
                    link.get("VariantOnTranscript/DNA"),link.get("VariantOnTranscript/RNA"),link.get("VariantOnTranscript/Protein"),
                    te,digit(te,0),digit(te,1),link.get(opts.getOrDefault("transcript-class-column","")),line(genome),line(link));
        }
        private static String line(Row row) { return row==ABSENT ? "" : Integer.toString(row.line()); }
        private static String digit(String id,int index) { return id.length()==2 ? id.substring(index,index+1) : ""; }
    }

    static Map<String,Object> run(Path path,Path queryFile,Map<String,String> opts,Path out) throws IOException {
        var data=read(path);
        checkColumn(data,GENOME,opts.get("genome-class-column"));
        checkColumn(data,ON_TRANSCRIPT,opts.get("transcript-class-column"));
        Map<String,Row> transcripts=byId(data,TRANSCRIPTS);
        Map<String,Row> genomes=byId(data,GENOME);
        Map<String,List<Row>> links=new LinkedHashMap<>();
        Set<List<String>> unique=new HashSet<>();
        for(Row link:data.sections.getOrDefault(ON_TRANSCRIPT,List.of())) {
            String id=numericId(link.get("id"),link.line());
            String tid=numericId(link.get("transcriptid"),link.line());
            if(!unique.add(List.of(id,tid))) throw invalid(link.line(),"duplicate variant/transcript link "+id+"/"+tid);
            links.computeIfAbsent(id,k->new ArrayList<>()).add(link);
        }
        List<Variant> selected=new ArrayList<>();
        Map<String,Integer> statuses=new TreeMap<>();
        String gene=opts.getOrDefault("gene",""), filterTx=opts.getOrDefault("transcript","");
        Set<String> ids=new LinkedHashSet<>(genomes.keySet());
        ids.addAll(links.keySet());
        for(String id:ids) {
            Row genome=genomes.getOrDefault(id,ABSENT);
            for(Row link:links.getOrDefault(id,List.of(ABSENT))) {
                Row tx=link==ABSENT ? ABSENT : transcripts.getOrDefault(numericId(link.get("transcriptid"),link.line()),ABSENT);
                String s=genome==ABSENT ? "missing_genome" : link==ABSENT ? "genome_only" : tx==ABSENT ? "missing_transcript" : "joined";
                statuses.merge(s,1,Integer::sum);
                Variant variant=new Variant(genome,link,tx,s);
                if((gene.isEmpty() || gene.equals(variant.gene())) && variant.transcriptMatches(filterTx)) selected.add(variant);
            }
        }
        try(var writer=Files.newBufferedWriter(out.resolve("variants.tsv"),StandardCharsets.UTF_8)) {
            tsv(writer,HEADER);
            for(int i=0;i<selected.size();i++) tsv(writer,selected.get(i).values(i+1L,opts));
        }
        var notes=new ArrayList<String>();
        if(data.version.isEmpty() || data.version.contains("?")) notes.add("The source omits a numeric release identifier. Preserve the saved export provenance.");
        if(statuses.containsKey("missing_genome") || statuses.containsKey("missing_transcript"))
            notes.add("Some linked record IDs have no definition in this file. Supply the associated full snapshot to resolve these rows.");
        if(selected.isEmpty()) notes.add("No variant projection matched the requested filters.");
        Map<String,Object> result=new LinkedHashMap<>();
        result.put("export_version",data.version);
        result.put("download_type",data.download);
        result.put("source_filter",data.filter);
        result.put("assembly_provenance",opts.containsKey("assembly")?"caller-declared":"unavailable");
        result.put("genome_class_column",opts.getOrDefault("genome-class-column",""));
        result.put("transcript_class_column",opts.getOrDefault("transcript-class-column",""));
        var counts=new TreeMap<String,Integer>();
        data.sections.forEach((k,v)->counts.put(k,v.size()));
        result.put("source_rows",counts);
        result.put("source_join_counts",statuses);
        result.put("selected_rows",selected.size());
        if(queryFile!=null) {
            var matches=LovdVariantsQuery.write(queryFile,selected,filterTx,out.resolve("matches.tsv"));
            result.put("query_status_counts",matches);
            if(matches.containsKey("missing") || matches.containsKey("multiple"))
                notes.add("The query table contains absent or nonunique keys. matches.tsv retains every hit and every missing request.");
        }
        result.put("warnings",notes);
        return result;
    }

    private static Map<String,Row> byId(LovdVariantsExport data,String section) throws IOException {
        Map<String,Row> ids=new LinkedHashMap<>();
        for(Row row:data.sections.getOrDefault(section,List.of())) {
            String id=numericId(row.get("id"),row.line());
            if(ids.putIfAbsent(id,row)!=null) throw invalid(row.line(),"duplicate "+section+" ID "+row.get("id"));
        }
        return ids;
    }

    private static void checkColumn(LovdVariantsExport data,String section,String requested) throws IOException {
        if(requested!=null && !data.columns.getOrDefault(section,List.of()).contains(requested))
            throw new IOException("Requested original assertion column "+requested+" is absent from "+section);
    }

    /** Tab-separated UTF-8 with double-quote framing/doubling for embedded tabs, newlines or quotes. */
    static void tsv(Writer out,List<String> values) throws IOException {
        for(int i=0;i<values.size();i++) {
            if(i!=0) out.write('\t');
            String s=values.get(i);
            if(s.indexOf('\t')>=0 || s.indexOf('\n')>=0 || s.indexOf('\r')>=0 || s.indexOf('"')>=0) {
                out.write('"');out.write(s.replace("\"","\"\""));out.write('"');
            } else out.write(s);
        }
        out.write('\n');
    }
}
