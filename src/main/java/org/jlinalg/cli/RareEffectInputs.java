/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedDataset.Variant;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.RareEffectReports.line;

final class RareEffectInputs {
    private RareEffectInputs() {}
    private enum Mask {
        LOF("lof","lof"), MIS("missense","mis"), SYN("synonymous","syn");
        final String annotation, shortName;
        Mask(String annotation,String shortName) { this.annotation = annotation; this.shortName = shortName; }
        String burden() { return shortName + "_UR"; }
    }
    private record Column(String id,Mask mask,boolean flipped,Variant site,int[] values) {}
    private record Calls(int[] values,boolean flipped,long mac,int missing) {}
    private record Axis(List<String> ids,int[] indices) {}

    private static Map<Mask,List<String>> groups(Path path,String gene,List<String> warnings) throws IOException {
        String[] ids = null, labels = null;
        try (var reader = textReader(path)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (!line.startsWith(gene + " ") && !line.startsWith(gene + "\t")) continue;
                String[] f = line.stripTrailing().split("[ \t]+");
                if (f.length < 2) continue;
                if (f[1].equals("var")) ids = f;
                else if (f[1].equals("anno")) labels = f;
                if (ids != null && labels != null) break;
            }
        }
        if (ids == null || labels == null || ids.length != labels.length)
            throw new IOException("Supply equal-length var and anno rows for gene " + gene);
        var result = new EnumMap<Mask,List<String>>(Mask.class);
        for (Mask mask : Mask.values()) result.put(mask,new ArrayList<>());
        var seen = new HashSet<String>();
        int other = 0;
        for (int i = 2; i < ids.length; i++) {
            Mask selected = null;
            for (Mask mask : Mask.values()) if (mask.annotation.equals(labels[i])) selected = mask;
            if (selected == null) { other++; continue; }
            if (ids[i].endsWith("_UR") || ids[i].equals("UR") || !seen.add(ids[i]))
                throw new IOException("Duplicate or reserved group variant ID " + ids[i]);
            result.get(selected).add(ids[i]);
        }
        if (other > 0) warnings.add("Ignored " + other + " group entries outside lof, missense and synonymous.");
        return result;
    }

    private static Set<String> present(Path prefix,Set<String> wanted) throws IOException {
        var selected = new HashSet<String>();
        try (var reader = Files.newBufferedReader(Path.of(prefix + ".bim"))) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+",3);
                if (fields.length < 2) throw new IOException("Malformed BIM variant record");
                if (wanted.contains(fields[1])) selected.add(fields[1]);
            }
        }
        return selected;
    }

    private static Set<String> samples(Path path) throws IOException {
        var ids = new LinkedHashSet<String>();
        try (var reader = textReader(path)) {
            String header = reader.readLine();
            if (header == null || !header.split("\t",-1)[0].equals("sample_id"))
                throw new IOException("--samples requires sample_id as the first header field");
            for (String line; (line = reader.readLine()) != null;) {
                String id = line.split("\t",2)[0];
                if (id.isBlank() || !ids.add(id)) throw new IOException("Empty or duplicate --samples ID " + id);
            }
        }
        return ids;
    }

    private static Axis axis(PlinkBedDataset bed,Set<String> filter,List<String> warnings) throws IOException {
        var ids = new ArrayList<String>();
        int[] mapped = new int[bed.samples().size()];
        var seen = new HashSet<String>();
        for (int i = 0; i < mapped.length; i++) {
            String id = bed.samples().get(i).individualId();
            if (!seen.add(id)) throw new IOException("RareEffect requires unique FAM IIDs across families: " + id);
            if (filter == null || filter.contains(id)) {
                mapped[ids.size()] = i;
                ids.add(id);
            }
        }
        if (ids.isEmpty()) throw new IOException("No FAM IIDs match the analysis sample list");
        if (filter != null && ids.size() < filter.size()) warnings.add((filter.size() - ids.size()) + " requested samples absent from FAM. The genotype axis uses the intersection.");
        return new Axis(ids,Arrays.copyOf(mapped,ids.size()));
    }

    private static Calls calls(PlinkBedDataset bed,Variant site,Axis axis) throws IOException {
        double[] raw = bed.readAllele1Dosages(site);
        long sum = 0;
        for (double x : raw) if (Double.isFinite(x)) sum += (int)x;
        boolean flipped = sum > raw.length;
        long mac = 0;
        int missing = 0;
        int[] values = new int[axis.ids().size()];
        for (int i = 0; i < values.length; i++) {
            double x = raw[axis.indices()[i]];
            if (!Double.isFinite(x)) { missing++; continue; }
            int dose = (int)(flipped ? 2 - x : x);
            values[i] = dose;
            mac += dose;
        }
        return new Calls(values,flipped,mac,missing);
    }

    private static Set<String> exclusions(Map<String,String> opts) throws IOException {
        var ids = new HashSet<String>();
        if (opts.containsKey("exclude-variants")) try (var reader = textReader(Path.of(opts.get("exclude-variants")))) {
            for (String line; (line = reader.readLine()) != null;)
                if (!line.isBlank()) ids.add(line.strip().split("\\s+",2)[0]);
        }
        return ids;
    }

    static void analyze(String op,Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String gene = required(opts,"gene");
        Path prefix = Path.of(required(opts,"bfile"));
        var group = groups(Path.of(required(opts,"groups")),gene,warnings);
        var wanted = new HashSet<String>();
        group.values().forEach(wanted::addAll);
        Set<String> found = present(prefix,wanted);
        int absent = wanted.size() - found.size();
        if (absent > 0) warnings.add(absent + " annotated variants absent from the BIM. Check the build and variant identifiers.");
        try (var bed = PlinkBedDataset.open(prefix,found)) {
            Axis axis = axis(bed,opts.containsKey("samples") ? samples(Path.of(opts.get("samples"))) : null,warnings);
            var sites = new HashMap<String,Variant>();
            for (Variant site : bed.selectedVariants()) sites.put(site.id(),site);
            manifest.put("gene",gene);
            manifest.put("fam_samples",bed.samples().size());
            manifest.put("analysis_samples",axis.ids().size());
            manifest.put("annotated_variants",wanted.size());
            manifest.put("variants_in_bim",found.size());
            manifest.put("allele_convention","BIM A1=ALT; determine flip from all FAM samples, missing dosage zero before and after flip");
            if (op.equals("score")) score(opts,out,manifest,warnings,group,sites,bed,axis);
            else prepare(opts,out,manifest,group,sites,bed,axis);
        }
    }

    private static void prepare(Map<String,String> opts,Path out,Map<String,Object> manifest,Map<Mask,List<String>> group,
                                Map<String,Variant> sites,PlinkBedDataset bed,Axis axis) throws IOException {
        int threshold = integer(opts,"mac-threshold",10,0,Integer.MAX_VALUE);
        var columns = new ArrayList<Column>();
        int n = axis.ids().size();
        try (var audit = Files.newBufferedWriter(out.resolve("variant-decisions.tsv"))) {
            line(audit,"variant","annotation","flipped","MAC","MAF","missing","decision");
            for (Mask mask : Mask.values()) {
                boolean whole = bool(opts,"collapse-" + mask.shortName,false);
                int cut = whole ? 0 : threshold;
                int[] burden = new int[n];
                boolean hasUltra = false;
                for (String id : group.get(mask)) {
                    Variant site = sites.get(id);
                    if (site == null) { line(audit,id,mask.annotation,"NA","NA","NA","NA","absent_bim"); continue; }
                    Calls c = calls(bed,site,axis);
                    double maf = c.mac() / (2.0 * n);
                    String action = "filtered";
                    if (maf < 0.01 && c.mac() >= cut) {
                        if (whole) {
                            for (int i = 0; i < n; i++) burden[i] += c.values()[i];
                            action = "whole_class_sum";
                        } else {
                            addColumn(columns,new Column(id,mask,c.flipped(),site,c.values()));
                            action = "individual";
                        }
                    } else if (maf > 0 && c.mac() < cut) {
                        for (int i = 0; i < n; i++) if (c.values()[i] > 0) burden[i] = 1;
                        hasUltra = true;
                        action = "carrier_indicator";
                    }
                    line(audit,id,mask.annotation,c.flipped(),c.mac(),maf,c.missing(),action);
                }
                if (whole || hasUltra) addColumn(columns,new Column(mask.burden(),mask,false,null,burden));
            }
        }
        if (columns.isEmpty()) throw new IOException("No eligible genotype columns. Check the mask, sample intersection and MAC threshold");
        try (var map = Files.newBufferedWriter(out.resolve("variants.tsv"));
             var matrix = Files.newBufferedWriter(out.resolve("genotypes.tsv"))) {
            line(map,"variant","annotation","flipped","POS","Allele1","Allele2");
            matrix.write("sample_id");
            for (Column c : columns) {
                Variant v = c.site();
                line(map,c.id(),c.mask().annotation,c.flipped(),v == null ? "NA" : v.position(),
                     v == null ? "NA" : v.allele2(),v == null ? "NA" : v.allele1());
                matrix.write('\t'); matrix.write(c.id());
            }
            matrix.write('\n');
            for (int i = 0; i < n; i++) {
                matrix.write(axis.ids().get(i));
                for (Column c : columns) { matrix.write('\t'); matrix.write(Integer.toString(c.values()[i])); }
                matrix.write('\n');
            }
        }
        manifest.put("matrix_columns",columns.size());
        manifest.put("mac_threshold",threshold);
    }

    private static void addColumn(List<Column> columns,Column next) throws IOException {
        long cells = (columns.size() + 1L) * next.values().length;
        if (cells > Math.min(100_000_000L,Runtime.getRuntime().maxMemory() / 12))
            throw new IOException("Prepared dosage matrix exceeds the memory bound. Narrow the gene or increase the Java heap");
        columns.add(next);
    }

    private static void score(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings,
                              Map<Mask,List<String>> group,Map<String,Variant> sites,PlinkBedDataset bed,Axis axis) throws IOException {
        var effects = RareEffectTables.effects(Path.of(required(opts,"effects")),required(opts,"gene"),opts.get("pheno"),warnings);
        Set<String> excluded = exclusions(opts);
        int n = axis.ids().size(), used = 0, fallback = 0, defaults = 0;
        double[][] score = new double[3][n];
        try (var audit = Files.newBufferedWriter(out.resolve("variant-weights.tsv"))) {
            line(audit,"variant","annotation","target_flipped","MAC","target_MAF","missing","weight_source","weight_on_counted_allele");
            for (Mask mask : Mask.values()) for (String id : group.get(mask)) {
                Variant site = sites.get(id);
                if (site == null) { line(audit,id,mask.annotation,"NA","NA","NA","NA","absent_bim","NA"); continue; }
                Calls c = calls(bed,site,axis);
                double maf = c.mac() / (2.0 * n);
                if (maf >= 0.01 || excluded.contains(id)) {
                    line(audit,id,mask.annotation,c.flipped(),c.mac(),maf,c.missing(),maf >= 0.01 ? "target_MAF" : "excluded","NA");
                    continue;
                }
                RareEffectTables.Effect e = effects.get(id);
                String source;
                double weight;
                if (e != null) {
                    e.check(site);
                    source = "individual";
                    weight = c.flipped() ? -e.beta() : e.beta();
                } else if ((e = effects.get(mask.burden())) != null) {
                    source = mask.burden();
                    weight = e.beta();
                    fallback++;
                } else {
                    source = "default_zero";
                    weight = 0;
                    defaults++;
                }
                used++;
                double[] component = score[mask.ordinal()];
                for (int i = 0; i < n; i++) component[i] += c.values()[i] * weight;
                line(audit,id,mask.annotation,c.flipped(),c.mac(),maf,c.missing(),source,weight);
            }
        }
        try (var output = Files.newBufferedWriter(out.resolve("scores.tsv"))) {
            line(output,"IID","PRS_lof","PRS_mis","PRS_syn","PRS");
            for (int i = 0; i < n; i++) {
                double total = score[0][i] + score[1][i] + score[2][i];
                if (!Double.isFinite(total)) throw new IOException("Nonfinite total for IID " + axis.ids().get(i) + ". Check the magnitude of the input effects");
                line(output,axis.ids().get(i),score[0][i],score[1][i],score[2][i],total);
            }
        }
        manifest.put("eligible_target_markers",used);
        manifest.put("class_effect_markers",fallback);
        manifest.put("default_zero_markers",defaults);
        if (used == 0) warnings.add("No target markers passed the group, BIM, target MAF and exclusion filters. All scores are zero.");
        if (defaults > 0) warnings.add(defaults + " markers have neither an individual nor a class effect. The archived scoring rule assigns zero.");
    }
}
