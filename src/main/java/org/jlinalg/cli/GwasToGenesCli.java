/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import org.apache.commons.csv.CSVRecord;
import java.util.function.ToDoubleFunction;

/** G2G scoring and discovery-stratum assignment from prepared human GWAS tables. */
final class GwasToGenesCli {
    private GwasToGenesCli() {}
    private record Locus(String stratum, String signal) {}
    private record Gene(String stratum, String name) {}
    private record Hit(String gene, double score, int sources, int percentile) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    gwas-to-genes score --evidence PAIRS.tsv --out NEW
                    gwas-to-genes assign --genes GENES.tsv --signals SIGNALS.tsv --out NEW
                    Use prepared GRCh37 evidence, or assign the top three genes per selected signal.
                    Inspect WARNINGS.md and analysis-status.json. SKIP3 missing input. FAIL2 invalid data.
                    See docs/literature/gwas-to-genes.md for schemas and reference checks.""");
            return 0;
        }
        try {
            var keys = switch (args[0]) {
                case "score" -> Set.of("out","evidence");
                case "assign" -> Set.of("out","genes","signals");
                default -> throw new IllegalArgumentException("Choose score or assign");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("gwas-to-genes",args[0],opts,out,err,(dir,m,w) -> {
                if (args[0].equals("score")) score(opts,dir,m,w);
                else assign(opts,dir,m,w);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gwas-to-genes --help.");
            return 2;
        }
    }

    private static void assign(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w) throws IOException {
        Pin genes = input(opts,"genes"), signals = input(opts,"signals");
        m.put("genes_sha256",genes.sha256());
        m.put("signals_sha256",signals.sha256());
        var issued = new HashSet<Gene>();
        var hits = new HashMap<Locus,List<Hit>>();
        int repeated = 0;
        try (var table = open(genes.path(),"stratum","gene","score","n_sources","percentile","signals")) {
            for (var r : table) {
                Gene gene = new Gene(field(r,"stratum"),field(r,"gene"));
                if (!issued.add(gene)) throw new IOException("Repeated gene in stratum " + gene);
                int sources = integer(r,"n_sources"), pct = integer(r,"percentile");
                if (sources > 6 || pct > 100) throw new IOException("Use 1 to 6 sources and percentiles from 1 to 100");
                Hit hit = new Hit(gene.name,number(field(r,"score"),"score"),sources,pct);
                var linked = new HashSet<String>();
                for (String id : field(r,"signals").split(",",-1)) {
                    if (id.isBlank() || !id.equals(id.strip())) throw new IOException("Check signal list for " + gene);
                    if (!linked.add(id)) { repeated++; continue; }
                    hits.computeIfAbsent(new Locus(gene.stratum,id),k -> new ArrayList<>()).add(hit);
                }
            }
        }
        if (issued.isEmpty()) throw new IOException("No scored genes");
        if (repeated > 0) w.add("Ignored " + repeated + " repeated signal identifiers within individual gene rows.");
        var selected = new LinkedHashMap<String,Set<String>>();
        var seen = new HashSet<Locus>();
        int missing = 0, ties = 0, qualified = 0;
        try (var table = open(signals.path(),"stratum","signal");
             var tops = output(dir,"top.tsv","stratum","signal","rank","gene","score","percentile","n_sources","high_confidence");
             var absent = output(dir,"unassigned.tsv","stratum","signal");
             var accepted = output(dir,"genes-selected.tsv","gene","discovery_strata")) {
            for (var r : table) {
                Locus key = new Locus(field(r,"stratum"),field(r,"signal"));
                if (!seen.add(key)) throw new IOException("Duplicate selected signal " + key);
                List<Hit> list = hits.get(key);
                if (list == null) {
                    missing++;
                    absent.printRecord(key.stratum,key.signal);
                    continue;
                }
                list.sort(Comparator.comparingDouble(Hit::score).reversed().thenComparing(Hit::gene));
                for (int i=0; i<Math.min(list.size(),3); i++) {
                    Hit h = list.get(i);
                    if (i+1 < list.size() && list.get(i+1).score == h.score) ties++;
                    boolean qualifies = i == 0 && h.sources >= 2;
                    tops.printRecord(key.stratum,key.signal,i+1,h.gene,h.score,h.percentile,h.sources,qualifies);
                    if (qualifies) {
                        qualified++;
                        selected.computeIfAbsent(h.gene,k -> new LinkedHashSet<>()).add(key.stratum);
                    }
                }
            }
            for (var e : selected.entrySet()) accepted.printRecord(e.getKey(),e.getValue().size());
        }
        if (seen.isEmpty()) throw new IOException("No signals requested");
        if (ties > 0) w.add("Resolved " + ties + " adjacent equal scores by gene name. Review the affected ranks.");
        if (missing > 0) w.add("No matching scored gene for " + missing + " signals. Check unassigned.tsv and stratum names.");
        if (qualified == 0) w.add("No winning gene had at least two evidence sources.");
        m.put("signals",seen.size());
        m.put("unassigned",missing);
        m.put("repeated_links",repeated);
        m.put("qualified_signals",qualified);
        m.put("distinct_qualified_genes",selected.size());
        genes.check();
        signals.check();
    }

    private record Evidence(String gene, String signal, int length, int ld, double raw, int sources) {}
    private record Summary(String gene, int length, int sources, String signals, double adjusted) {}
    private record Fit(double xMean, double yMean, double slope) {
        double residual(double x, double y) { return y - yMean - slope * (x - xMean); }
    }
    private static <T> Fit regress(List<T> values, ToDoubleFunction<T> x, ToDoubleFunction<T> y,
                                  String label, List<String> warnings) {
        double mx = values.stream().mapToDouble(x).average().orElseThrow();
        double my = values.stream().mapToDouble(y).average().orElseThrow();
        double xy = 0, xx = 0;
        for (T row : values) {
            double d = x.applyAsDouble(row) - mx;
            xy += d * (y.applyAsDouble(row) - my);
            xx += d * d;
        }
        if (xx == 0) warnings.add(label + " is constant. Used an intercept-only adjustment.");
        return new Fit(mx,my,xx == 0 ? 0 : xy / xx);
    }

    private static int integer(CSVRecord row, String name) throws IOException {
        return positive(field(row,name),name);
    }
    private static int bit(CSVRecord row, String name) throws IOException {
        return switch (field(row,name)) {
            case "1" -> 1;
            case "0" -> 0;
            default -> throw new IOException("Use 0 or 1 for " + name);
        };
    }
    private static double qtl(CSVRecord r, String prefix) throws IOException {
        int independent = bit(r,prefix+"_independent");
        double points = switch (field(r,prefix)) {
            case "none" -> 0;
            case "smr","coloc" -> 1;
            case "both" -> 1.5;
            default -> throw new IOException("Expected none, smr, coloc or both for " + prefix);
        };
        if (points == 0 && independent != 0) throw new IOException("No " + prefix + " support for independence bonus");
        return points + independent;
    }
    private static double coding(CSVRecord r) throws IOException {
        double q = number(field(r,"magma_fdr"),"magma_fdr");
        if (q < 0 || q > 1) throw new IOException("Expected MAGMA FDR in [0,1]");
        double impact = switch (field(r,"coding")) {
            case "none" -> 0;
            case "benign" -> 0.5;
            case "damaging" -> 1;
            default -> throw new IOException("Use none, benign or damaging for coding");
        };
        return impact + (q < 0.05 ? 0.5 : 0);
    }

    private static void score(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w) throws IOException {
        var input = input(opts,"evidence");
        m.put("evidence_sha256",input.sha256());
        var groups = new LinkedHashMap<String,List<Evidence>>();
        var coordinates = new HashMap<Gene,List<Object>>();
        var loci = new HashMap<Locus,List<Object>>();
        var seen = new HashSet<List<String>>();
        int dropped = 0;
        try (var in = open(input.path(),"stratum","gene","signal","chr","start","end","pos","ld_bp",
                     "closest","eqtl","eqtl_independent","pqtl","pqtl_independent","magma_fdr","coding","abc","pops");
             var excluded = output(dir,"excluded.tsv","stratum","gene","signal","reason")) {
            for (var r : in) {
                String st = field(r,"stratum"), gene = field(r,"gene"), sig = field(r,"signal"), chr = field(r,"chr");
                int start = integer(r,"start"), end = integer(r,"end"), pos = integer(r,"pos");
                int ld = Integer.parseInt(field(r,"ld_bp"));
                if (end <= start || ld < 0 || sig.contains(",") || !sig.strip().equals(sig))
                    throw new IOException("Check endpoints, signal and LD window at row " + r.getRecordNumber());
                if (!seen.add(List.of(st,gene,sig))) throw new IOException("Duplicate gene-signal pair within " + st);
                List<Object> region = List.of(chr,start,end), marker = List.of(chr,pos,ld);
                var old = coordinates.putIfAbsent(new Gene(st,gene),region);
                var original = loci.putIfAbsent(new Locus(st,sig),marker);
                if ((old != null && !old.equals(region)) || (original != null && !original.equals(marker)))
                    throw new IOException("Inconsistent gene or signal metadata at row " + r.getRecordNumber());
                double raw = 0;
                int n = 0;
                for (double value : new double[]{1.5*bit(r,"closest"),qtl(r,"eqtl"),qtl(r,"pqtl"),
                        coding(r),bit(r,"abc"),1.5*bit(r,"pops")}) {
                    raw += value;
                    if (value > 0) n++;
                }
                boolean near = Math.min(Math.abs(start-pos),Math.abs(end-pos)) <= 500000;
                if (!near || raw == 0) {
                    excluded.printRecord(st,gene,sig,near ? "NO_SUPPORT" : "OUTSIDE_ENDPOINT_WINDOW");
                    dropped++;
                } else {
                    groups.computeIfAbsent(st,k -> new ArrayList<>()).add(new Evidence(gene,sig,end-start,ld,raw,n));
                }
            }
        }
        if (seen.isEmpty()) throw new IOException("No evidence rows");
        if (dropped > 0) w.add("Excluded " + dropped + " pairs. Review excluded.tsv and endpoint distances.");
        m.put("pairs",seen.size());
        m.put("excluded",dropped);
        try (var pairs = output(dir,"pairs.tsv","stratum","gene","signal","raw","n_sources","ld_residual");
             var genes = output(dir,"genes.tsv","stratum","gene","score","n_sources","percentile","signals","rank","before_length")) {
            for (var entry : groups.entrySet()) {
                String st = entry.getKey();
                var rows = entry.getValue();
                Fit ld = regress(rows,Evidence::ld,Evidence::raw,st+" LD window",w);
                var byGene = new LinkedHashMap<String,List<Evidence>>();
                for (Evidence e : rows) {
                    pairs.printRecord(st,e.gene,e.signal,e.raw,e.sources,ld.residual(e.ld,e.raw));
                    byGene.computeIfAbsent(e.gene,k -> new ArrayList<>()).add(e);
                }
                var summaries = new ArrayList<Summary>();
                var order = Comparator.<Evidence>comparingDouble(e -> ld.residual(e.ld,e.raw))
                        .reversed().thenComparing(Evidence::signal);
                for (var candidates : byGene.values()) {
                    var best = Collections.min(candidates,order);
                    double adjusted = ld.residual(best.ld,best.raw) + (candidates.size()>1 ? 1 : 0);
                    String ids = String.join(",",candidates.stream().map(Evidence::signal).toList());
                    summaries.add(new Summary(best.gene,best.length,best.sources,ids,adjusted));
                }
                Fit length = regress(summaries,Summary::length,Summary::adjusted,st+" gene length",w);
                ToDoubleFunction<Summary> value = a -> length.residual(a.length,a.adjusted);
                summaries.sort(Comparator.comparingDouble(value).reversed().thenComparing(Summary::gene));
                int rank = 0;
                for (Summary s : summaries) {
                    int pct = 100 - (int)(100L*rank/summaries.size());
                    genes.printRecord(st,s.gene,value.applyAsDouble(s),s.sources,pct,s.signals,++rank,s.adjusted);
                }
            }
        }
        if (groups.isEmpty()) w.add("No supported proximal pairs survived. Do not interpret empty ranks.");
        input.check();
    }
}
