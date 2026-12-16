/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Workbook-facing audits for the two published PEACOK applications. */
final class PeacokStudy {
    private PeacokStudy() {}
    static final Set<String> PHENOTYPE_OPTIONS = Set.of("input","counts","out");
    static final Set<String> BURDEN_OPTIONS = Set.of("input","threshold","coverage","include-somatic","out");
    static final String HELP = """
            peacok phenotype-index --input S1.tsv[.gz] [--counts BINARY.tsv[.gz]] --out NEW
              Index literal phenotype IDs and the published R041 type, chapter and sample fields.
              Optional binary rows use phenotype,genotype,model,FF,FT,TF,TT; report counts after
              cohort selection separately from phenotype dictionary values, plus optional carrier/case checks.
            peacok select-burdens --input ST10.tsv[.gz] [--threshold 1e-8 --coverage hits-only|complete
              --include-somatic false] --out NEW
              Use PC1 P <= threshold, matched gene/model PC2 P > threshold and the published Somatic flag.
              Missing PC2 values stay explicit in hits-only input; complete requires them for PC1 hits.
              best.tsv retains paper-rule ties. released-best.tsv and figure2-reconstruction.tsv separately
              apply the released first minimum and plotted model precedence.
            """;

    private static final List<String> META = List.of("phenotype","type","field_id","coding_value",
            "icd10_chapter","plain_english_name","cases_count","controls_count","grp","ctgy");
    private static CSVParser open(Path path,String... columns) throws IOException {
        var format=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).setIgnoreSurroundingSpaces(false).get();
        CSVParser table=format.parse(FollowupSupport.textReader(path));
        List<String> header=table.getHeaderNames();
        if(header.contains("") || new HashSet<>(header).size()!=header.size() || !header.containsAll(List.of(columns))) {
            table.close();
            throw new IOException("Check unique input headers including " + Arrays.toString(columns));
        }
        return table;
    }

    private record Phenotype(String type, Long cases, Long controls, boolean nominal) {}
    private static long count(String value,String field) throws IOException {
        try {
            long n=new BigDecimal(value).longValueExact();
            if(n >= 0) return n;
        } catch (ArithmeticException | NumberFormatException ignored) {}
        throw new IOException("Invalid nonnegative integer in " + field + ": " + value);
    }
    private static Long optionalCount(String s,String field) throws IOException {
        return s.isBlank() || s.equals("NA") || s.equals(".") ? null : count(s,field);
    }
    private static String optionalMatch(CSVRecord r,String name,long value) throws IOException {
        if (!r.isMapped(name)) return "unavailable";
        Long n=optionalCount(r.get(name),name);
        return n == null ? "unavailable" : n == value ? "match" : "mismatch";
    }

    static void phenotypes(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var input = PhmTables.input(opts,"input");
        Map<String,Phenotype> ids=new LinkedHashMap<>();
        Map<String,Integer> types=new TreeMap<>();
        int nominal=0;
        var header=new ArrayList<>(META);header.add("literal_100_100");header.add("dictionary_binary_total");
        try (var src=open(input.path(),META.toArray(String[]::new));
             var tab=VariantScoreAnalysis.output(out,"phenotypes.tsv",header.toArray(String[]::new))) {
            for(CSVRecord r:src) {
                String id=PhmTables.field(r,"phenotype"), type=PhmTables.field(r,"type");
                if (!Set.of("binary","quantitative").contains(type)) throw new IOException("Unexpected type for " + id + ": " + type);
                Long a=optionalCount(r.get("cases_count"),"cases_count"), b=optionalCount(r.get("controls_count"),"controls_count");
                boolean label=Objects.equals(a,100L) && Objects.equals(b,100L);
                if (ids.putIfAbsent(id,new Phenotype(type,a,b,label)) != null)
                    throw new IOException("Repeated phenotype identifier: " + id);
                var values=new ArrayList<Object>();for(String k:META) values.add(r.get(k));
                values.add(label);
                values.add(type.equals("binary") && !label && a!=null && b!=null ? Math.addExact(a,b) : "NA");
                tab.printRecord(values.toArray());types.merge(type,1,Integer::sum);
                if (label) nominal++;
            }
        }
        if(ids.isEmpty()) throw new IOException("No phenotype definitions supplied");
        input.check();manifest.put("phenotype_source_sha256",input.sha256());manifest.put("unique_phenotypes",ids.size());
        manifest.put("type_counts",types);manifest.put("literal_100_100",nominal);
        if(opts.containsKey("counts")) joinCounts(opts,out,ids,manifest,warnings);
    }

    private static void joinCounts(Map<String,String> opts,Path out,Map<String,Phenotype> index,
                                   Map<String,Object> manifest,List<String> warnings) throws Exception {
        var counts=PhmTables.input(opts,"counts");
        long rows=0,unknown=0,disagree=0;
        try (var src=open(counts.path(),"phenotype","genotype","model","FF","FT","TF","TT");
             var tab=VariantScoreAnalysis.output(out,"contingencies.tsv","input_row","phenotype","genotype","model",
                     "dictionary_status","FF","FT","TF","TT","analysis_cases","analysis_controls","analysis_carriers",
                     "analysis_noncarriers","analysis_total","reported_carriers_check","reported_cases_check",
                     "dictionary_margin_comparison")) {
            for(CSVRecord r:src) {
                String id=PhmTables.field(r,"phenotype");
                Phenotype ph=index.get(id);
                long ff=count(PhmTables.field(r,"FF"),"FF"), ft=count(PhmTables.field(r,"FT"),"FT");
                long tf=count(PhmTables.field(r,"TF"),"TF"), tt=count(PhmTables.field(r,"TT"),"TT");
                long cases=Math.addExact(tf,tt), controls=Math.addExact(ff,ft);
                long carriers=Math.addExact(ft,tt), noncarriers=Math.addExact(ff,tf);
                String car=optionalMatch(r,"carrier",carriers), cas=optionalMatch(r,"case",cases);
                if (car.equals("mismatch") || cas.equals("mismatch")) disagree++;
                String status,comparison;
                if (ph==null) {status="unmatched";comparison="unavailable";unknown++;}
                else if(!ph.type().equals("binary")) {status="type_mismatch";comparison="unavailable";unknown++;}
                else {
                    status="matched";
                    if(ph.nominal()) comparison="literal_100_100";
                    else if(ph.cases()==null || ph.controls()==null) comparison="unavailable";
                    else comparison=ph.cases()==cases && ph.controls()==controls ? "same" : "different";
                }
                tab.printRecord(r.getRecordNumber(),id,PhmTables.field(r,"genotype"),PhmTables.field(r,"model"),
                        status,ff,ft,tf,tt,cases,controls,carriers,noncarriers,Math.addExact(cases,controls),car,cas,comparison);
                rows++;
            }
        }
        counts.check();manifest.put("contingency_source_sha256",counts.sha256());manifest.put("contingency_rows",rows);
        manifest.put("unmatched_or_nonbinary",unknown);manifest.put("published_margin_mismatches",disagree);
        if(unknown>0 || disagree>0) warnings.add("Inspect contingencies.tsv for " + unknown + " unmatched or nonbinary IDs and " + disagree + " reported margin mismatches.");
    }

    private record Key(String gene,String model) {}
    private record Result(double p,String pLiteral,String carriers,String beta,String lower,String upper,boolean somatic) {}
    private static double probability(String text) throws IOException {
        double p=PhmTables.number(text,"P");
        if(p<0 || p>1) throw new IOException("P must lie in [0,1]");
        return p;
    }
    private static boolean somatic(String text) throws IOException {
        if(text.equals("1")) return true;
        if(text.equals("0")) return false;
        throw new IOException("Somatic column must contain 0 or 1");
    }
    private static boolean eligible(String status) {
        return status.equals("measured_pc2_pass") || status.equals("pc2_unreported_in_hits");
    }

    private record Test(Key key,String phenotype,Result result) {}
    private record Stratum(String gene,String level) {}

    private static void firstMin(Map<Stratum,Test> groups,Stratum k,Test t) {
        Test old=groups.get(k);
        if(old==null || t.result().p()<old.result().p()) groups.put(k,t);
    }

    /** Report and plotting code use distinct gene/phenotype and gene/effect bins. */
    private static void released(List<Test> source,Path out,double cutoff,Map<String,Object> manifest) throws IOException {
        Map<Stratum,Test> byPhenotype=new LinkedHashMap<>();
        for(Test t:source) {
            if(t.result().p()<=cutoff && !t.key().model().equals("ptv5pcnt"))
                firstMin(byPhenotype,new Stratum(t.key().gene(),t.phenotype()),t);
        }
        Map<Stratum,Test> byModelClass=new LinkedHashMap<>();
        String[] header={"gene","phenotype","model","p","carriers","beta","lower","upper","somatic"};
        try(var best=VariantScoreAnalysis.output(out,"released-best.tsv",header)) {
            for(Test t:byPhenotype.values()) {
                writeReleased(best,t);
                String group=switch(t.key().model()){case "ptv" -> "PTV";case "syn" -> "Synonymous";default -> "Other";};
                firstMin(byModelClass,new Stratum(t.key().gene(),group),t);
            }
        }
        // Figure 2 orders PTV models first, then drops repeated genes, somatic signals and HBB.
        var candidates=new ArrayList<>(byModelClass.values());
        candidates.sort(Comparator.comparing((Test t)->!t.key().model().equals("ptv")));
        Set<String> seen=new HashSet<>();List<Test> plotted=new ArrayList<>();
        for(Test t:candidates) {
            if(seen.add(t.key().gene()) && !t.result().somatic() && !t.key().gene().equals("HBB")) plotted.add(t);
        }
        plotted.sort(Comparator.comparingDouble(t->Double.parseDouble(t.result().beta())));
        try(var figure=VariantScoreAnalysis.output(out,"figure2-reconstruction.tsv",header)) {
            for(Test t:plotted) writeReleased(figure,t);
        }
        manifest.put("released_first_gene_phenotype_minima",byPhenotype.size());
        manifest.put("figure2_reconstructed_rows",plotted.size());
    }

    private static void writeReleased(VariantScoreAnalysis.TableWriter dest,Test t) throws IOException {
        Result r=t.result();dest.printRecord(t.key().gene(),t.phenotype(),t.key().model(),r.pLiteral(),r.carriers(),
                r.beta(),r.lower(),r.upper(),r.somatic());
    }

    static void burdens(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var file=PhmTables.input(opts,"input");
        double cutoff=probability(opts.getOrDefault("threshold","1e-8"));
        String coverage=opts.getOrDefault("coverage","hits-only");
        if(!Set.of("hits-only","complete").contains(coverage)) throw new IOException("Use --coverage hits-only or complete");
        boolean include=PhmTables.flag(opts,"include-somatic",false);
        Map<Key,Result> first=new LinkedHashMap<>(),second=new LinkedHashMap<>();
        List<Test> source=new ArrayList<>();
        try(var src=open(file.path(),"Gene","Model","Phenotype","Number of Carriers","P","Beta","Beta Lower","Beta Upper","Somatic")) {
            for(CSVRecord r:src) {
                Key k=new Key(PhmTables.field(r,"Gene"),PhmTables.field(r,"Model"));
                String pc=PhmTables.field(r,"Phenotype"),p=PhmTables.field(r,"P"),n=PhmTables.field(r,"Number of Carriers");
                Map<Key,Result> group=switch(pc){case "PC1" -> first;case "PC2" -> second;default -> throw new IOException("Unexpected phenotype " + pc);};
                count(n,"Number of Carriers");String b=PhmTables.field(r,"Beta"),lo=PhmTables.field(r,"Beta Lower"),hi=PhmTables.field(r,"Beta Upper");
                PhmTables.number(b,"Beta"); PhmTables.number(lo,"Beta Lower"); PhmTables.number(hi,"Beta Upper");
                Result data=new Result(probability(p),p,n,b,lo,hi,somatic(PhmTables.field(r,"Somatic")));
                source.add(new Test(k,pc,data));
                if(group.putIfAbsent(k,data)!=null) throw new IOException("Duplicate " + pc + " record for " + k);
            }
        }
        if(first.isEmpty()) throw new IOException("No PC1 burden results were supplied");
        Map<Key,String> decisions=new LinkedHashMap<>();
        Map<String,Double> minima=new HashMap<>();
        for(var entry:first.entrySet()) {
            Key k=entry.getKey();Result a=entry.getValue(),b=second.get(k);
            String status;
            if(a.p()>cutoff) status="pc1_above_threshold";
            else if(b==null && coverage.equals("complete")) throw new IOException("Missing PC2 test for "+k+" in --coverage complete");
            else if(!include && a.somatic()) status="somatic_excluded";
            else if(b==null) status="pc2_unreported_in_hits";
            else status=b.p()>cutoff ? "measured_pc2_pass" : "measured_pc2_excluded";
            decisions.put(k,status);
            if(eligible(status)) minima.merge(k.gene(),a.p(),Math::min);
        }
        String[] header={"gene","model","pc1_p","pc2_p","carriers","beta","lower","upper","somatic","status","best_for_gene"};
        long ties=0,omitted=0;
        try(var models=VariantScoreAnalysis.output(out,"models.tsv",header);var best=VariantScoreAnalysis.output(out,"best.tsv",header)) {
            for(var entry:first.entrySet()) {
                Key k=entry.getKey();Result a=entry.getValue(),b=second.get(k);String status=decisions.get(k);
                boolean chosen=eligible(status) && a.p()==minima.get(k.gene());
                Object[] row={k.gene(),k.model(),a.pLiteral(),b==null ? "NA" : b.pLiteral(),a.carriers(),
                        a.beta(),a.lower(),a.upper(),a.somatic(),status,chosen};
                models.printRecord(row);if(chosen){best.printRecord(row);ties++;}if(b==null) omitted++;
            }
        }
        released(source,out,cutoff,manifest);
        file.check();manifest.put("source_sha256",file.sha256());manifest.put("threshold",cutoff);manifest.put("coverage",coverage);
        manifest.put("include_somatic",include);manifest.put("pc1_rows",first.size());manifest.put("pc2_rows",second.size());
        manifest.put("pc2_without_pc1",second.keySet().stream().filter(k->!first.containsKey(k)).count());
        manifest.put("pc1_without_pc2",omitted);manifest.put("selected_genes",minima.size());manifest.put("best_model_rows",ties);
        if(omitted>0) warnings.add("PC2 P is unavailable for " + omitted + " PC1 model rows. In hits-only coverage, retained unmatched models are conditional on the completeness of the released significant-hit list.");
    }
}
