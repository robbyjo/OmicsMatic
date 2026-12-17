/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R018. Table transformations from the deposited MSK and DFCI analysis scripts. */
final class TidyverseCli {
    private TidyverseCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    tidyverse prepare --cohort msk|dfci --samples TSV --patients TSV --mutations TSV --out NEW
                      --skip 4 skips four metadata lines in each clinical input. Use 0 for plain headers.
                    tidyverse propensity --classified TSV --out NEW
                      Tabulate primary specimens by tumor, gene, class and metastatic indicator, N >= 100.
                    tidyverse survival --classified TSV --gene LABEL --tumor-type LABEL --out NEW
                      Select the highest mutation class per sample and the study's wild-type comparison.
                      Both evaluation commands require preclassified records. No models are fitted.
                      SKIP3 missing file. FAIL2 invalid data. Read WARNINGS.md and docs/literature/tidyverse.md.""");
            return 0;
        }
        try {
            String op = args[0];
            var keys = switch (op) {
                case "prepare" -> Set.of("cohort","samples","patients","mutations","skip","out");
                case "propensity" -> Set.of("classified","out");
                case "survival" -> Set.of("classified","gene","tumor-type","out");
                default -> throw new IOException("Choose prepare, propensity or survival");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), keys);
            return VariantScoreAnalysis.execute("tidyverse", op, opts, out, err, (dir, m, warnings) -> {
                m.put("engine", "Java R018 Zenodo 20038793");
                if (op.equals("prepare")) prepare(opts, dir, m, warnings);
                else {
                    Pin source = input(opts, "classified");
                    if (op.equals("propensity")) propensity(source.path(), dir, m, warnings);
                    else survival(source.path(), dir, m, warnings, FollowupSupport.required(opts,"gene"),
                            FollowupSupport.required(opts,"tumor-type"));
                    source.check();
                    m.put("input_sha256", Map.of("classified",source.sha256()));
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See tidyverse --help.");
            return 2;
        }
    }

    private static CSVParser table(Path path, int skip, String... required) throws IOException {
        var reader = FollowupSupport.textReader(path);
        try {
            for (int i=0; i<skip; i++) if (reader.readLine()==null)
                throw new IOException("Check --skip for the two clinical tables");
            var t = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                    .setIgnoreSurroundingSpaces(false).get().parse(reader);
            var h = t.getHeaderNames();
            if (new HashSet<>(h).size()!=h.size() || h.stream().anyMatch(String::isBlank)
                    || !h.containsAll(Arrays.asList(required)))
                throw new IOException("Check unique columns in " + path + " including " + Arrays.toString(required));
            return t;
        } catch (IOException | RuntimeException e) {
            reader.close();
            throw e;
        }
    }

    private static boolean missing(String value) {
        return value.isEmpty() || value.equals("NA");
    }

    private static String key(CSVRecord row, String column) throws IOException {
        String value = field(row, column);
        if (missing(value) || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check missing or padded " + column + " at record " + row.getRecordNumber());
        return value;
    }

    private static Map<String,String> values(CSVRecord row) {
        var data = row.toMap();
        data.replaceAll((k,v) -> missing(v) ? "NA" : v);
        return data;
    }

    private static void emit(VariantScoreAnalysis.TableWriter out, List<String> cols, Map<String,String> row)
            throws IOException {
        out.printRecord(cols.stream().map(c -> row.getOrDefault(c, "NA")).toArray());
    }

    private static String tumor(String code) {
        return switch (code) {
            case "COAD","READ","COADREAD" -> "CRC";
            case "IDC","ILC" -> "BRCA";
            case "HGSOC","CCOV","LGSOC","CCBOV" -> "OV";
            case "UEC","USC","UCS" -> "UCEC";
            case "PAAD","PANET" -> "PAAD";
            case "LUAD","LUNE" -> "LUAD";
            case "UTUC","BLCA" -> "BLCA";
            case "SKCM","MUP","CSCC","UM","ARMM","HNMUCM","VMM","URMM","ESMM" -> "MEL";
            case "HCC","IHCH","GBC","EHCH","GBAD" -> "HCC";
            default -> code;
        };
    }

    private static Integer count(String raw, String name) throws IOException {
        if (missing(raw)) return null;
        double v = number(raw,name);
        if (v<0 || v>Integer.MAX_VALUE || v!=Math.rint(v))
            throw new IOException("Supply nonnegative integer counts for " + name);
        return (int)v;
    }

    private static Map<String,Integer> mutations(Path path, Path dir, boolean dfci,
            Map<String,Object> m, List<String> warnings) throws IOException {
        var counts = new HashMap<String,Integer>();
        String protein = dfci ? "Amino_Acid_Change" : "HGVSp_Short";
        Map<String,String> rename = Map.of("Tumor_Sample_Barcode","sample","Hugo_Symbol","gene",
                "Start_Position","from","End_Position","to","t_alt_count","NV","t_ref_count","NR",
                "Reference_Allele","ref","Tumor_Seq_Allele1","alt",protein,"HGVSp_Short");
        long rows=0, kept=0, undefined=0;
        try (var in = table(path,0,"Chromosome")) {
            if (!in.getHeaderNames().containsAll(rename.keySet()))
                throw new IOException("Check mutation columns " + rename.keySet());
            var names = new ArrayList<>(in.getHeaderNames().stream().map(k -> rename.getOrDefault(k,k)).toList());
            names.addAll(List.of("chr","DP","VAF"));
            if (new HashSet<>(names).size()!=names.size())
                throw new IOException("Remove conflicting mutation column names before preparation");
            var cols = new ArrayList<>(List.of("sample","chr","from","to","ref","alt","NV","DP","gene","HGVSp_Short"));
            for (String name : names) if (!cols.contains(name)) cols.add(name);
            try (var out = output(dir,"genomic.tsv",cols.toArray(String[]::new))) {
                for (var row : in) {
                    rows++;
                    String sample = key(row,"Tumor_Sample_Barcode");
                    Integer nv = count(row.get("t_alt_count"),"t_alt_count");
                    Integer nr = count(row.get("t_ref_count"),"t_ref_count");
                    Integer dp = nv==null || nr==null ? null : Math.addExact(nv,nr);
                    if (dfci && (dp==null || dp<=0 || nv<=0)) continue;
                    var data = new HashMap<String,String>();
                    values(row).forEach((k,v) -> data.put(rename.getOrDefault(k,k),v));
                    data.put("chr","chr"+key(row,"Chromosome"));
                    int from = positive(data.get("from"),"Start_Position");
                    int end = positive(data.get("to"),"End_Position");
                    if (end<from) throw new IOException("End_Position precedes Start_Position");
                    data.put("to",Long.toString(end+1L));
                    data.put("NV", nv==null ? "NA" : nv.toString());
                    data.put("NR", nr==null ? "NA" : nr.toString());
                    data.put("DP", dp==null ? "NA" : dp.toString());
                    data.put("VAF", dp==null ? "NA" : Double.toString((double)nv/dp));
                    if (dp==null || dp==0) undefined++;
                    emit(out,cols,data);
                    counts.merge(sample,1,Integer::sum);
                    kept++;
                }
            }
        }
        if (rows==0) throw new IOException("Supply mutation rows");
        if (undefined>0) warnings.add("Check " + undefined + " MSK rows with undefined VAF. These rows still contribute to sample counts.");
        m.put("mutation_rows",rows);
        m.put("retained_mutation_rows",kept);
        return counts;
    }

    private static void prepare(Map<String,String> opts, Path dir, Map<String,Object> m,
            List<String> warnings) throws IOException {
        String cohort = FollowupSupport.required(opts,"cohort");
        if (!Set.of("msk","dfci").contains(cohort)) throw new IOException("Choose --cohort msk or dfci");
        boolean dfci = cohort.equals("dfci");
        int skip = FollowupSupport.integer(opts,"skip",4,0,4);
        if (skip!=0 && skip!=4) throw new IOException("Choose --skip 0 or 4");
        Pin p = input(opts,"patients"), s = input(opts,"samples"), v = input(opts,"mutations");
        var counts = mutations(v.path(),dir,dfci,m,warnings);
        String diagnosis = dfci ? "ONCOTREE_PRIMARY_DIAGNOSIS" : "ONCOTREE_CODE";
        var patientRows = new HashMap<String,Map<String,String>>();
        var samples = new HashSet<String>();
        var eligible = new TreeSet<String>();
        int unmatched=0, purityExcluded=0;
        try (var patients = table(p.path(),skip,"PATIENT_ID");
             var specimens = table(s.path(),skip,"PATIENT_ID","SAMPLE_ID","TUMOR_PURITY",diagnosis)) {
            var cols = new ArrayList<>(List.of("sample","purity","tumor_type"));
            var overlap = new HashSet<>(patients.getHeaderNames());
            overlap.retainAll(specimens.getHeaderNames());
            overlap.remove("PATIENT_ID");
            if (!Collections.disjoint(overlap,Set.of("SAMPLE_ID","TUMOR_PURITY",diagnosis)))
                throw new IOException("Keep sample identifiers, purity and diagnosis on the sample side of the join");
            for (String col : specimens.getHeaderNames()) if (!col.equals("SAMPLE_ID") && !col.equals(diagnosis))
                cols.add(overlap.contains(col) ? col+".x" : col);
            for (String col : patients.getHeaderNames()) if (!col.equals("PATIENT_ID")) {
                cols.add(overlap.contains(col) ? col+".y" : col);
            }
            if (new HashSet<>(cols).size()!=cols.size()) throw new IOException("Conflicting clinical column names");
            for (var row : patients) {
                String patient = key(row,"PATIENT_ID");
                var data = values(row);
                for (String col : overlap) data.put(col+".y",data.remove(col));
                if (patientRows.put(patient,data)!=null)
                    throw new IOException("Resolve duplicate PATIENT_ID in patients");
            }
            // Patient-only rows of the full join have missing specimen purity, so they always drop.
            try (var clinical = output(dir,"clinical.tsv",cols.toArray(String[]::new));
                 var ids = output(dir,"ok_samples.tsv","sample")) {
                for (var row : specimens) {
                    String sample = key(row,"SAMPLE_ID"), patient = key(row,"PATIENT_ID");
                    if (!samples.add(sample)) throw new IOException("Resolve duplicate SAMPLE_ID in samples");
                    String raw = row.get("TUMOR_PURITY");
                    double purity = missing(raw) ? Double.NaN : number(raw,"TUMOR_PURITY")/100;
                    if (purity<0 || purity>1) throw new IOException("Supply TUMOR_PURITY as a percentage in [0,100]");
                    if (Double.isNaN(purity) || (dfci && purity<=0.1)) { purityExcluded++; continue; }
                    if (counts.getOrDefault(sample,0)<2) continue;
                    var data = values(row);
                    for (String col : overlap) data.put(col+".x",data.remove(col));
                    if (patientRows.containsKey(patient)) data.putAll(patientRows.get(patient));
                    else unmatched++;
                    data.put("purity", Double.toString(purity));
                    data.put("sample",sample);
                    data.put("tumor_type",tumor(data.get(diagnosis)));
                    emit(clinical,cols,data);
                    eligible.add(sample);
                }
                for (String id : eligible) ids.printRecord(id);
            }
        }
        if (patientRows.isEmpty() || samples.isEmpty()) throw new IOException("Supply clinical patient and sample rows");
        p.check(); s.check(); v.check();
        m.put("input_sha256",Map.of("patients",p.sha256(),"samples",s.sha256(),"mutations",v.sha256()));
        m.put("samples",samples.size()); m.put("purity_excluded",purityExcluded);
        m.put("eligible_samples",eligible.size()); m.put("missing_patient_matches",unmatched);
        if (eligible.isEmpty()) warnings.add("No samples met both the purity and mutation-count criteria. Check IDs and cohort.");
        if (unmatched>0) warnings.add("Review " + unmatched + " retained specimens with no patient match. Patient fields are NA.");
        warnings.add("Only clinical.tsv is restricted to ok_samples.tsv. genomic.tsv retains the script's entire prepared mutation table.");
    }

    private record Group(String tumor, String gene) {}
    private record Stratum(String label, String metastatic) {
        static final Comparator<Stratum> ORDER = Comparator.comparing((Stratum s) -> missing(s.label))
                .thenComparing(Stratum::label).thenComparing(Stratum::metastatic);
    }

    private static void propensity(Path path, Path dir, Map<String,Object> m, List<String> warnings) throws IOException {
        var groups = new TreeMap<Group,Map<Stratum,Set<String>>>(Comparator.comparing(Group::tumor).thenComparing(Group::gene));
        int rows=0, unknown=0, unclassified=0, eligible=0;
        try (var in = table(path,0,"sample","tumor_type","gene","class","genotype","type","MET_COUNT");
             var out = output(dir,"propensity.tsv","tumor_type","gene","N","min.n","class","metastatic","n")) {
            for (var row : in) {
                rows++;
                String sample = key(row,"sample");
                if (!row.get("type").equals("Primary") || missing(row.get("tumor_type"))) continue;
                String tumor = row.get("tumor_type");
                if (tumor.equals("LUAD")) {
                    String genotype = row.get("genotype");
                    tumor += (genotype.contains("KRAS") ? ":mKRAS" : ":wKRAS")
                            + (genotype.contains("EGFR") ? ":mEGFR" : ":wEGFR");
                }
                if (tumor.contains("BRCA")) tumor = tumor.replace("ILC ","").replace("IDC ","");
                Integer mets = count(row.get("MET_COUNT"),"MET_COUNT");
                if (mets==null) unknown++;
                boolean noClass = missing(row.get("class"));
                if (noClass) unclassified++;
                var stratum = new Stratum(noClass ? "NA" : key(row,"class"),mets==null ? "NA" : mets>0 ? "1" : "0");
                var group = new Group(tumor,key(row,"gene"));
                groups.computeIfAbsent(group, g -> new TreeMap<>(Stratum.ORDER))
                        .computeIfAbsent(stratum, k -> new HashSet<>()).add(sample);
            }
            for (var group : groups.entrySet()) {
                var summary = group.getValue().values().stream().mapToLong(Set::size).summaryStatistics();
                if (summary.getSum()<100) continue;
                eligible++;
                for (var stratum : group.getValue().entrySet())
                    out.printRecord(group.getKey().tumor,group.getKey().gene,summary.getSum(),summary.getMin(),
                            stratum.getKey().label,stratum.getKey().metastatic,stratum.getValue().size());
            }
        }
        if (rows==0) throw new IOException("Supply classified rows");
        m.put("eligible_groups",eligible); m.put("groups",groups.size());
        if (unknown>0) warnings.add("Review " + unknown + " primary rows with missing MET_COUNT. NA is a separate stratum.");
        if (unclassified>0) warnings.add("Review " + unclassified + " primary rows with missing class. NA is a separate stratum.");
        if (eligible==0) warnings.add("No primary group reached N >= 100. Check type labels and subgroup counts.");
        warnings.add("N sums distinct sample counts within observed strata. One sample can contribute to multiple strata.");
    }

    private static void survival(Path path, Path dir, Map<String,Object> m, List<String> warnings,
            String gene, String tumor) throws IOException {
        String base = gene.split(":",-1)[0];
        if (!base.matches("[A-Za-z0-9_-]+")) throw new IOException("Use a literal gene label before any colon");
        var mutant = new TreeMap<String,Map<String,String>>();
        var wt = new TreeMap<String,Map<String,String>>();
        var classes = List.of("PWK","BK","PMK");
        int rows=0;
        try (var in = table(path,0,"sample","tumor_type","gene","class","genotype");
             var out = output(dir,"survival.tsv",in.getHeaderNames().toArray(String[]::new))) {
            for (var row : in) {
                rows++;
                String sample = key(row,"sample");
                if (!tumor.equals(row.get("tumor_type"))) continue;
                if (gene.equals(row.get("gene"))) {
                    int rank = classes.indexOf(row.get("class"));
                    if (rank<0) throw new IOException("Use PWK, BK or PMK on matching mutations");
                    var previous = mutant.get(sample);
                    if (previous==null || rank>classes.indexOf(previous.get("class"))) mutant.put(sample,values(row));
                }
                if ((missing(row.get("genotype")) || !row.get("genotype").contains(base)) && !wt.containsKey(sample)) {
                    var data = values(row);
                    data.put("gene",gene); data.put("class","WT");
                    wt.put(sample,data);
                }
            }
            for (var row : mutant.values()) emit(out,in.getHeaderNames(),row);
            for (var row : wt.values()) emit(out,in.getHeaderNames(),row);
        }
        if (rows==0) throw new IOException("Supply classified rows");
        m.put("mutant_samples",mutant.size()); m.put("wild_type_samples",wt.size());
        if (mutant.isEmpty() || wt.isEmpty()) warnings.add("A comparison group is empty. Review tumor labels and genotype strings.");
        if (!Collections.disjoint(mutant.keySet(),wt.keySet()))
            warnings.add("Some samples occur in both groups. Resolve inconsistent genotype strings before analysis.");
        warnings.add("WT follows substring absence in each genotype string. Check missing values, overlapping names and upstream subgroup selection.");
    }
}
