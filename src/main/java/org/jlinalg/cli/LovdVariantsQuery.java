/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class LovdVariantsQuery {
    private LovdVariantsQuery() {}
    private static final Set<String> NAMES=Set.of("query_id","namespace","value","gene","transcript","chromosome");
    private static final Set<String> KINDS=Set.of("record_id","dbid","hgvs_c","hgvs_g");
    record Key(String kind,String value) {}
    record Request(String id,Key key,String raw,String gene,String transcript,String chrom) {}
    record Hit(int index,LovdVariants.Variant variant) {}

    static Map<String,Integer> write(Path file,List<LovdVariants.Variant> variants,String globalTranscript,Path target) throws IOException {
        var requests=read(file,globalTranscript);
        Map<Key,List<Hit>> index=new HashMap<>();
        Set<String> kinds=new LinkedHashSet<>();
        for(var r:requests) {
            index.computeIfAbsent(r.key(),k->new ArrayList<>());
            kinds.add(r.key().kind());
        }
        for(int i=0;i<variants.size();i++) {
            var v=variants.get(i);
            for(var kind:kinds) {
                var wanted=index.get(new Key(kind,v.key(kind)));
                if(wanted!=null) wanted.add(new Hit(i+1,v));
            }
        }
        Map<String,Integer> counts=new TreeMap<>();
        try(var out=Files.newBufferedWriter(target)) {
            LovdVariants.tsv(out,List.of("query_id","namespace","value","gene","transcript","chromosome","status","match_count",
                    "variant_row","record_id","dbid","matched_gene","matched_transcript","matched_ensembl_transcript","matched_hgvs_c","matched_hgvs_g"));
            for(var r:requests) {
                var hits=index.get(r.key()).stream().filter(h->(r.gene().isEmpty() || r.gene().equals(h.variant().gene()))
                        && (r.chrom().isEmpty() || r.chrom().equals(h.variant().genome().get("chromosome")))
                        && h.variant().transcriptMatches(r.transcript())).toList();
                String status=hits.isEmpty()?"missing":hits.size()==1?"unique":"multiple";
                counts.merge(status,1,Integer::sum);
                var prefix=List.of(r.id(),r.key().kind(),r.raw(),r.gene(),r.transcript(),r.chrom(),status,Integer.toString(hits.size()));
                if(hits.isEmpty()) {
                    var fields=new ArrayList<>(prefix);fields.addAll(Collections.nCopies(8,""));LovdVariants.tsv(out,fields);
                } else {
                    for(var h:hits) {
                        var fields=new ArrayList<>(prefix);
                        var v=h.variant();
                        fields.addAll(List.of(Integer.toString(h.index()),v.id(),v.key("dbid"),v.gene(),v.transcript().get("id_ncbi"),
                                v.transcript().get("id_ensembl"),v.key("hgvs_c"),v.key("hgvs_g")));
                        LovdVariants.tsv(out,fields);
                    }
                }
            }
        }
        return counts;
    }

    private static List<Request> read(Path path,String transcriptFilter) throws IOException {
        List<Request> requests=new ArrayList<>();
        try(var input=LovdVariantsExport.reader(path)) {
            String head=input.readLine();
            if(head==null) throw new IOException("Empty LOVD query file");
            if(head.startsWith("\uFEFF")) head=head.substring(1);
            var cols=List.of(head.split("\t",-1));
            if(!cols.containsAll(List.of("query_id","namespace","value")) || !NAMES.containsAll(cols) || new HashSet<>(cols).size()!=cols.size())
                throw new IOException("Query header requires query_id, namespace, value; optional columns are gene, transcript and chromosome");
            Set<String> ids=new HashSet<>();
            int lineno=1;
            String line;
            while((line=input.readLine())!=null) {
                lineno++;
                if(line.isEmpty()) continue;
                String[] cells=line.split("\t",-1);
                if(cells.length!=cols.size()) throw LovdVariantsExport.invalid(lineno,"incorrect query column count");
                Map<String,String> data=new HashMap<>();
                for(int i=0;i<cells.length;i++) data.put(cols.get(i),cells[i]);
                String id=data.get("query_id"),kind=data.get("namespace"),raw=data.get("value");
                if(id.isBlank() || !ids.add(id) || raw.isEmpty() || !KINDS.contains(kind))
                    throw LovdVariantsExport.invalid(lineno,"expected a distinct query_id, nonempty value and a supported namespace");
                String tx=data.getOrDefault("transcript",""), chr=data.getOrDefault("chromosome","");
                if(tx.isEmpty()) tx=transcriptFilter;
                if(kind.equals("hgvs_c") && tx.isEmpty()) throw LovdVariantsExport.invalid(lineno,"hgvs_c requires a transcript accession including its source version");
                if(kind.equals("hgvs_g") && chr.isEmpty()) throw LovdVariantsExport.invalid(lineno,"hgvs_g requires the original chromosome label");
                String value=kind.equals("record_id") ? LovdVariantsExport.numericId(raw,lineno) : raw;
                requests.add(new Request(id,new Key(kind,value),raw,data.getOrDefault("gene",""),tx,chr));
            }
        }
        return requests;
    }
}
