/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** The published four numeric sheets of Li et al., AJHG 2024, Table S3. */
final class DeepRipeStudy {
    private DeepRipeStudy() { }
    private static final List<String> SCORE_HEADER=List.of("RBP","Model","Variant","Ref_score","Alt_Score");
    private static final List<String> HIT_HEADER=List.of("RBP","P.Value");
    private static final Pattern VARIANT=Pattern.compile("([^_]+)_([0-9]+)_([0-9]+)_(.+)_([A-Za-z-]+)/([A-Za-z-]+)_([+-])");

    private record Model(String rbp, String name) { }
    private static class Stats {
        int total, measured;
        double sum;
        void add(Double magnitude) {
            total++;
            if (magnitude!=null) { measured++; sum+=magnitude; }
        }
    }

    static Map<String,Object> run(Path file, Path out) throws IOException {
        var summaries=new LinkedHashMap<String,Object>();
        var hits=new LinkedHashMap<String,Map<String,String>>();
        int missing=0;
        try (var book=new DeepRipeWorkbook(file);
             var scores=Files.newBufferedWriter(out.resolve("study-scores.tsv"));
             var groups=Files.newBufferedWriter(out.resolve("rbp-models.tsv"))) {
            row(scores,"cohort","source_sheet","source_row","rbp","model","variant","chromosome","start","end","annotation",
                    "first_reported_allele","second_reported_allele","strand","reported_ref_score","reported_alt_score",
                    "alt_minus_ref_score","absolute_difference","status");
            row(groups,"cohort","rbp","model","rows","complete_scores","mean_absolute_difference");
            for (String cohort : List.of("CMC","BGVEX")) {
                String sheet=cohort+"_DeepRiPE_RBPs";
                var variants=new HashSet<String>();
                var alleles=new HashSet<String>();
                var rbps=new HashSet<String>();
                var models=new LinkedHashMap<Model,Stats>();
                var counts=new int[2];
                read(book,sheet,SCORE_HEADER,(number,values)->{
                    String rbp=required(values.get(0),"RBP");
                    String model=required(values.get(1),"Model");
                    String source=values.get(2);
                    var match=VARIANT.matcher(source);
                    if (!match.matches()) throw new IOException("Unrecognized paper variant at "+sheet+"!C"+number+": "+source);
                    String chromosome=match.group(1), start=match.group(2), end=match.group(3);
                    String first=match.group(5), second=match.group(6);
                    variants.add(source);
                    alleles.add(String.join(":",chromosome,start,end,first,second));
                    rbps.add(rbp);
                    String ref=values.get(3), alt=values.get(4);
                    Double reference=probability(ref), alternate=probability(alt);
                    Double delta=reference!=null && alternate!=null ? alternate-reference : null;
                    Double absolute=delta==null ? null : Math.abs(delta);
                    models.computeIfAbsent(new Model(rbp,model),k->new Stats()).add(absolute);
                    counts[0]++;
                    if (delta==null) counts[1]++;
                    row(scores,cohort,sheet,Integer.toString(number),rbp,model,source,chromosome,start,end,match.group(4),
                            first,second,match.group(7),ref,alt,asText(delta),asText(absolute),delta==null?"MISSING_SCORE":"OK");
                });
                for (var entry : models.entrySet()) {
                    Stats s=entry.getValue();
                    row(groups,cohort,entry.getKey().rbp(),entry.getKey().name(),Integer.toString(s.total),
                            Integer.toString(s.measured),s.measured==0 ? "NA" : Double.toString(s.sum/s.measured));
                }
                var significant=new LinkedHashMap<String,String>();
                hits.put(cohort,significant);
                read(book,cohort+"_Significant_DeepRiPE_RBPs",HIT_HEADER,(number,values)->{
                    String name=required(values.get(0),"RBP");
                    if (probability(values.get(1))==null || significant.putIfAbsent(name,values.get(1))!=null)
                        throw new IOException("Missing published P.Value or duplicate RBP at "+cohort+" hit row "+number);
                });
                summaries.put(cohort,Map.of("score_rows",counts[0],"missing",counts[1],"variant_and_exon_labels",variants.size(),
                        "distinct_reported_locus_alleles",alleles.size(),"rbps",rbps.size(),"rbp_models",models.size(),
                        "reported_significant_rbps",significant.size()));
                missing+=counts[1];
            }
        }
        var cmc=hits.get("CMC"); var bgv=hits.get("BGVEX");
        var union=new TreeSet<>(cmc.keySet()); union.addAll(bgv.keySet());
        int shared=0;
        try (var writer=Files.newBufferedWriter(out.resolve("reported-rbps.tsv"))) {
            row(writer,"rbp","CMC_reported","CMC_p","BGVEX_reported","BGVEX_p","shared");
            for (String name:union) {
                boolean a=cmc.containsKey(name), b=bgv.containsKey(name);
                if(a && b) shared++;
                row(writer,name,Boolean.toString(a),cmc.getOrDefault(name,"NA"),Boolean.toString(b),
                        bgv.getOrDefault(name,"NA"),Boolean.toString(a&&b));
            }
        }
        var warnings=new ArrayList<String>();
        warnings.add("The signed difference follows the spreadsheet’s Ref_score and Alt_Score labels. Before interpreting its sign as a genomic allele effect, verify the reported alleles and strand against the human reference.");
        warnings.add("The workbook supplies query scores and reported significant P values. Recomputing the paired tests requires the original matched control draws. Missing P values are unreported.");
        if(missing>0) warnings.add(missing+" rows lack one or both allele scores. These rows retain their original identifiers and missing status.");
        return Map.of("cohorts",summaries,"shared_reported_rbps",shared,"union_reported_rbps",union.size(),"warnings",warnings,
                "study","P238 Table S3","direction","Reported Alt_Score minus Ref_score. Genomic reference orientation requires an external sequence check.");
    }

    private static void read(DeepRipeWorkbook book,String sheet,List<String> header,DeepRipeWorkbook.Rows source) throws IOException {
        boolean[] checked={false};
        book.rows(sheet,(number,values)->{
            if (values.stream().allMatch(String::isEmpty)) return;
            if (!checked[0]) {
                if (!values.equals(header)) throw new IOException("Expected columns "+header+" in "+sheet);
                checked[0]=true;
            } else {
                if(values.size()>header.size()) throw new IOException("Unexpected columns in "+sheet+" row "+number);
                while(values.size()<header.size()) values.add("");
                source.accept(number,values);
            }
        });
        if(!checked[0]) throw new IOException("No table header in "+sheet);
    }

    static String required(String value,String name) throws IOException {
        if(value.isBlank()) throw new IOException("Missing "+name);
        return value;
    }
    static Double probability(String value) throws IOException {
        if(value.isBlank() || value.equals("NA") || value.equals(".")) return null;
        double x=Double.parseDouble(value);
        if(!Double.isFinite(x) || x<0 || x>1) throw new IOException("A binding score or probability must be in [0,1]: "+value);
        return x;
    }
    static String asText(Double value) { return value==null ? "NA" : Double.toString(value); }
    static void row(BufferedWriter writer,String... fields) throws IOException {
        for(int i=0;i<fields.length;i++) {
            String s=fields[i];
            if(s.indexOf('\t')>=0 || s.indexOf('\n')>=0 || s.indexOf('\r')>=0)
                throw new IOException("Unexpected multiline or tab-separated source label");
            if(i>0) writer.write('\t');
            writer.write(s);
        }
        writer.newLine();
    }
}
