/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Offline P169 cancer annotation of supplied human gene symbols and measured records. */
final class CancerProfilesCli {
    private CancerProfilesCli() {}
    private static final String REV="3a42581a7fdf90ff33d955b0b8135f71217412ec";
    private static final String HELP="""
            cancer-profiles annotate --input genes.tsv --out NEW [--query symbols.tsv]
              [--tractability evidence.tsv] [--priority scores.tsv] [--fitness models.tsv]
              [--max-fitness -2]
            Supply symbol, drugs_late_phase and drugs_early_phase. Use blank or NA for missing values.
            Exact symbols only. Default query includes every row of genes.tsv. No network access.
            Replays supplied research annotations. No treatment prediction or recommendation.
            SKIP3 restore a missing table. FAIL2 check names, duplicate rows or numeric columns.
            See docs/literature/cancer-profiles.md for schemas and version differences.""";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.println(HELP); return 0; }
        try {
            if (!args[0].equals("annotate")) throw new IOException("Choose annotate");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","query","tractability","priority","fitness","max-fitness","out"));
            return VariantScoreAnalysis.execute("cancer-profiles","annotate",opts,out,err,
                    (dir,m,w)->annotate(opts,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See cancer-profiles --help.");
            return 2;
        }
    }

    private record Gene(String name,String late,String early,String approved,String function,
                        String lines,String category,String tumors) {}
    private record Evidence(String category,String support) {}
    private record Score(String symbol,String tumor,double value) {}
    private record Fitness(String symbol,String model,double value,String tissue,String cancer,String site,String status) {}
    private record Tissue(String symbol,String tissue) {}

    private static final class Profile {
        final String symbol;
        final Gene gene;
        final Map<String,Evidence> types=new LinkedHashMap<>();
        final Set<String> tumors=new LinkedHashSet<>();
        int scoreRows,fitnessRows;
        Profile(String symbol,Gene gene) { this.symbol=symbol; this.gene=gene; }
    }

    private static String value(CSVRecord row,String column) {
        String raw=row.isMapped(column)?row.get(column):"";
        return raw.isBlank() || raw.equals("NA")?"":raw;
    }

    private static String required(CSVRecord row,String column) throws IOException {
        String raw=field(row,column);
        if (raw.equals("NA")) throw new IOException("Missing "+column+" at row "+row.getRecordNumber());
        return raw;
    }

    private static CSVPrinter report(Path dir,String name,String... header) throws IOException {
        var writer=CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve(name+".tsv")));
        writer.printRecord((Object[])header);
        return writer;
    }

    private static void annotate(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warnings)
            throws IOException {
        var files=new LinkedHashMap<String,Pin>();
        for (String key:List.of("input","query","tractability","priority","fitness")) {
            if (!key.equals("input") && !opts.containsKey(key)) continue;
            Pin p=input(opts,key);
            m.put(key+"_sha256",p.sha256());
            files.put(key,p);
        }
        boolean tract=files.containsKey("tractability"), priority=files.containsKey("priority"),
                fitness=files.containsKey("fitness");
        if (opts.containsKey("max-fitness") && !fitness) throw new IOException("--max-fitness needs --fitness");
        double cutoff=number(opts.getOrDefault("max-fitness","-2"),"max-fitness");
        var genes=new LinkedHashMap<String,Gene>();
        boolean hasCategory,hasTumors;
        try (var csv=open(files.get("input").path(),"symbol","drugs_late_phase","drugs_early_phase")) {
            hasCategory=csv.getHeaderNames().contains("reported_tractability");
            hasTumors=csv.getHeaderNames().contains("reported_priority");
            for (var row:csv) {
                String id=required(row,"symbol"), count=value(row,"depmap_cell_lines");
                if (!count.isEmpty() && !count.equals("0")) positive(count,"depmap_cell_lines");
                var gene=new Gene(value(row,"genename"),value(row,"drugs_late_phase"),value(row,"drugs_early_phase"),
                        value(row,"approved_drugs"),value(row,"gene_function"),count,
                        value(row,"reported_tractability"),value(row,"reported_priority"));
                if (genes.put(id,gene)!=null) throw new IOException("Repeated input symbol at row "+row.getRecordNumber());
            }
        }
        if (genes.isEmpty()) throw new IOException("Empty gene annotation table");
        var query=new LinkedHashMap<String,Profile>();
        if (files.containsKey("query")) {
            try (var csv=open(files.get("query").path(),"symbol")) {
                for (var row:csv) {
                    String id=required(row,"symbol");
                    if (query.put(id,new Profile(id,genes.get(id)))!=null)
                        throw new IOException("Repeated query symbol at row "+row.getRecordNumber());
                }
            }
        } else genes.forEach((key,g)->query.put(key,new Profile(key,g)));
        if (query.isEmpty()) throw new IOException("Empty gene query");
        if (tract) tractability(files.get("tractability").path(),query,dir);
        if (priority) priority(files.get("priority").path(),query,dir);
        if (fitness) {
            m.put("max_fitness",cutoff);
            fitness(files.get("fitness").path(),query,dir,cutoff);
        }
        for (Pin file:files.values()) file.check();
        int late=0,early=0,drugs=0,missing=0,reported=0,tractGenes=0,scoreGenes=0,fitnessGenes=0,differences=0;
        try (var profiles=report(dir,"profiles","symbol","matched","gene_function","depmap_cell_lines",
                "reported_tractability","reported_priority","tractability_rows","priority_rows","fitness_rows");
             var targets=report(dir,"target_drugs","symbol","genename","drugs_late_phase","drugs_early_phase","approved_drugs");
             var audit=report(dir,"summary_check","symbol","reported_tractability","detail_categories","category_check",
                     "reported_priority","detail_tumors","priority_check")) {
            for (Profile p:query.values()) {
                Gene g=p.gene;
                if (g==null) missing++;
                else {
                    if (!g.late.isEmpty()) late++;
                    if (!g.early.isEmpty()) early++;
                    if (!g.lines.isEmpty()) reported++;
                    if (!g.late.isEmpty() || !g.early.isEmpty()) {
                        targets.printRecord(p.symbol,g.name,g.late,g.early,g.approved);
                        drugs++;
                    }
                }
                if (!p.types.isEmpty()) tractGenes++;
                if (p.scoreRows>0) scoreGenes++;
                if (p.fitnessRows>0) fitnessGenes++;
                String category=g==null?"":g.category,tumors=g==null?"":g.tumors;
                profiles.printRecord(p.symbol,g!=null,g==null?"":g.function,g==null?"":g.lines,
                        category,tumors,tract?p.types.size():"",priority?p.scoreRows:"",fitness?p.fitnessRows:"");
                var categories=new LinkedHashSet<String>();
                for (Evidence item:p.types.values()) categories.add(item.category);
                String c=compare(category,categories,tract && hasCategory && g!=null);
                String t=compare(tumors,p.tumors,priority && hasTumors && g!=null);
                if (different(c) || different(t)) differences++;
                audit.printRecord(p.symbol,category,String.join(",",categories),c,tumors,String.join(",",p.tumors),t);
            }
        }
        m.put("reference_commit",REV);
        m.put("queried",query.size());
        m.put("unmatched",missing);
        m.put("late_phase_genes",late);
        m.put("early_phase_genes",early);
        m.put("target_drug_genes",drugs);
        m.put("depmap_counts_present",reported);
        if (tract) m.put("tractability_genes",tractGenes);
        if (priority) m.put("priority_genes",scoreGenes);
        if (fitness) m.put("fitness_genes",fitnessGenes);
        m.put("summary_differences",differences);
        warnings.add("P169 reports oncoEnrichR 1.4.2.1. The available comparison source is 1.4.2. "
                +"These are supplied research annotations. Do not infer treatment benefit, safety or approval status.");
        if (missing>0) warnings.add(missing+" symbols absent from the gene table. Review matched in profiles.tsv.");
        if (differences>0) warnings.add(differences+" summary/detail differences. Inspect summary_check.tsv. Both inputs are preserved.");
    }

    private static boolean different(String status) {
        return status.equals("different") || status.equals("summary_subset");
    }

    private static String compare(String summary,Set<String> details,boolean enabled) {
        if (!enabled) return "not_checked";
        var unique=new HashSet<String>();
        for (String field:summary.split(",")) if (!field.isBlank()) unique.add(field.strip());
        if (unique.equals(details)) return "match";
        return !unique.isEmpty() && details.containsAll(unique)?"summary_subset":"different";
    }

    private static void tractability(Path table,Map<String,Profile> query,Path dir) throws IOException {
        try (var csv=open(table,"symbol","drug_type","category","support")) {
            for (var row:csv) {
                Profile p=query.get(required(row,"symbol"));
                if (p==null || p.gene==null) continue;
                String type=switch (required(row,"drug_type")) {
                    case "Antibody" -> "AB";
                    case "Small molecules/compounds" -> "SM";
                    default -> throw new IOException("Check drug_type at row "+row.getRecordNumber());
                };
                Evidence e=new Evidence(required(row,"category"),value(row,"support"));
                if (p.types.put(type,e)!=null) throw new IOException("Duplicate symbol and drug type at row "+row.getRecordNumber());
            }
        }
        for (String type:List.of("AB","SM")) {
            var sorted=new ArrayList<Profile>();
            for (var p:query.values()) if (p.gene!=null) sorted.add(p);
            Comparator<String> order=Comparator.nullsLast(Comparator.naturalOrder());
            sorted.sort(Comparator.<Profile,String>comparing(p->{
                Evidence e=p.types.get(type);
                return e==null?null:e.category;
            },order).thenComparingInt(p->{
                Evidence e=p.types.get(type);
                return e==null?0:-e.support.codePointCount(0,e.support.length());
            }));
            try (var out=report(dir,type.equals("AB")?"tractability_ab":"tractability_sm",
                    "symbol",type+"_tractability_category",type+"_tractability_support")) {
                for (Profile p:sorted) {
                    Evidence e=p.types.get(type);
                    out.printRecord(p.symbol,e==null?"":e.category,e==null?"":e.support);
                }
            }
        }
    }

    private static void priority(Path table,Map<String,Profile> query,Path dir) throws IOException {
        var scores=new ArrayList<Score>();
        try (var csv=open(table,"symbol","tumor_type","priority_score")) {
            for (var row:csv) {
                Profile p=query.get(required(row,"symbol"));
                if (p==null) continue;
                String tumor=required(row,"tumor_type");
                scores.add(new Score(p.symbol,tumor,number(field(row,"priority_score"),"priority_score")));
                p.scoreRows++;
                // P169 shortens this label in Table 9 only. Retain the full detail label in priority.tsv.
                p.tumors.add(tumor.equals("Colorectal Carcinoma")?"Colorectal":tumor);
            }
        }
        scores.sort(Comparator.comparingDouble(Score::value).reversed());
        try (var out=report(dir,"priority","symbol","tumor_type","priority_score")) {
            for (Score s:scores) out.printRecord(s.symbol,s.tumor,s.value);
        }
    }

    private static void fitness(Path table,Map<String,Profile> query,Path dir,double cutoff) throws IOException {
        var hits=new ArrayList<Fitness>();
        var tissueCounts=new HashMap<Tissue,Integer>();
        try (var csv=open(table,"symbol","model_name","scaled_BF","tissue")) {
            for (var row:csv) {
                Profile p=query.get(required(row,"symbol"));
                if (p==null || value(row,"scaled_BF").isEmpty()) continue;
                double score=number(field(row,"scaled_BF"),"scaled_BF");
                if (score>cutoff) continue;
                String tissue=required(row,"tissue");
                hits.add(new Fitness(p.symbol,required(row,"model_name"),score,tissue,
                        value(row,"cancer_type"),value(row,"sample_site"),value(row,"tissue_status")));
                tissueCounts.merge(new Tissue(p.symbol,tissue),1,Integer::sum);
                p.fitnessRows++;
            }
        }
        // Source joins from the query, preserving query order for equal values.
        var rank=new HashMap<String,Integer>();
        for (String id:query.keySet()) rank.put(id,rank.size());
        hits.sort(Comparator.comparingDouble(Fitness::value).thenComparingInt(f->rank.get(f.symbol)));
        try (var out=report(dir,"fitness","symbol","model_name","scaled_BF","tissue","cancer_type",
                "sample_site","tissue_status","n_gene_tissue","n_gene")) {
            for (Fitness h:hits) out.printRecord(h.symbol,h.model,h.value,h.tissue,h.cancer,h.site,h.status,
                    tissueCounts.get(new Tissue(h.symbol,h.tissue)),query.get(h.symbol).fitnessRows);
        }
    }
}
