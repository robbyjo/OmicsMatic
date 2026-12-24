/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.genetics.MultivariateLdsc.Trait;
import org.jlinalg.xwas.LdscLiability;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Read a single annotation and harmonize already munged, forward-strand summary data. */
final class MultivariateLdscInputs {
    private MultivariateLdscInputs() {}
    record Marker(String id, int chr, int bp, double ld, double weight) {}
    record Counts(String name, int rows, int missing, int unmatched, double cutoff, int outliers,
                  int retained, int palindromes, double conversion) {}
    record Data(List<Trait> traits, List<Counts> counts, List<Marker> markers, double[] ld,
                double[] weights, long m, List<Pin> pins) {}
    private record Spec(String name, Pin file, LdscLiability scale) {}
    private record Score(int bp, double value) {}

    static Data read(Map<String,String> opt, Map<String,Object> manifest, List<String> warnings) throws IOException {
        List<Pin> pins = new ArrayList<>();
        Pin spec = input(opt, "traits");
        pins.add(spec);
        List<Spec> specs = specifications(spec, pins);
        var chromosomes = select(opt);
        Path ldDir = Path.of(FollowupSupport.required(opt, "ld")).toAbsolutePath().normalize();
        Path wDir = opt.containsKey("wld")
                ? Path.of(FollowupSupport.required(opt, "wld")).toAbsolutePath().normalize() : null;
        List<Marker> markers = new ArrayList<>();
        long m = 0;
        int missing = 0, extraWeights = 0;
        var seen = new HashSet<String>();
        var seenWeights = new HashSet<String>();
        for (int chr : chromosomes) {
            String prefix = chr + ".l2.";
            Path count = ldDir.resolve(prefix + "M_5_50");
            pins.add(Pin.read(count));
            if (Files.size(count) > 256) throw new IOException("Expected one M value in " + count);
            double value = number(Files.readString(count).strip(), "M_5_50");
            if (value <= 0 || value > Integer.MAX_VALUE || value != Math.rint(value))
                throw new IOException("Expected one positive integer count in " + count);
            m += (long) value;
            String shard = prefix + "ldscore.gz";
            var panel = scores(ldDir.resolve(shard), chr, pins, seen);
            var weights = wDir == null ? panel : scores(wDir.resolve(shard), chr, pins, seenWeights);
            int used = 0;
            for (var entry : panel.entrySet()) {
                var id = entry.getKey();
                var x = entry.getValue();
                var w = weights.get(id);
                if (w == null) {
                    missing++;
                    continue;
                }
                if (w.bp != x.bp) throw new IOException("LD and weight positions disagree for " + id);
                markers.add(new Marker(id, chr, x.bp, x.value, w.value));
                used++;
            }
            extraWeights += weights.size() - used;
        }
        seen.clear();
        seenWeights.clear();
        if (markers.isEmpty()) throw new IOException("No matched LD scores. Check identifiers and genome build");
        markers.sort(Comparator.comparingInt(Marker::chr).thenComparingInt(Marker::bp));
        int size = markers.size();
        Map<String,Integer> index = new HashMap<>();
        double[] ld = new double[size], weights = new double[size];
        int ties = 0;
        for (int k = 0; k < size; k++) {
            Marker x = markers.get(k);
            index.put(x.id, k);
            ld[k] = x.ld;
            weights[k] = x.weight;
            if (k > 0 && x.chr == markers.get(k-1).chr && x.bp == markers.get(k-1).bp) ties++;
        }
        if (ties > 0) warnings.add(ties + " tied positions use LD file order. Verify ties at block boundaries against the order in each study.");
        if (missing + extraWeights > 0) warnings.add(missing + " LD rows lacked weights and " + extraWeights
                + " weights lacked LD rows. Only matched rows enter the analysis. Check reference coverage.");
        double threshold = opt.containsKey("chisq-max") ? FollowupSupport.number(opt, "chisq-max", 0) : Double.NaN;
        if (threshold <= 0) throw new IOException("Use a positive --chisq-max");
        var traits = new ArrayList<Trait>();
        var counts = new ArrayList<Counts>();
        byte[] alleles = new byte[size];
        for (Spec s : specs) {
            Trait t = new Trait(s.name, new double[size], new double[size], new byte[size], s.scale);
            counts.add(readTrait(s, t, index, markers, alleles, threshold));
            traits.add(t);
        }
        if (counts.stream().anyMatch(c -> c.missing + c.unmatched + c.outliers > 0))
            warnings.add("Rows were excluded. Check trait-qc.tsv for missing fields, unmatched IDs and chi-square filters.");
        if (counts.stream().anyMatch(c -> c.palindromes > 0))
            warnings.add("Palindromic SNPs retained. Verify strand alignment independently before interpreting signed results.");
        manifest.put("chromosomes", chromosomes);
        manifest.put("M", m);
        manifest.put("matched_reference_markers", size);
        manifest.put("separate_weights", wDir != null);
        manifest.put("weight_only", extraWeights);
        manifest.put("missing_weights", missing);
        var hashes = new LinkedHashMap<String,String>();
        for (Pin pin : pins) hashes.put(pin.path().toString(), pin.sha256());
        manifest.put("input_sha256", hashes);
        return new Data(traits, counts, markers, ld, weights, m, pins);
    }

    private static List<Integer> select(Map<String,String> opt) throws IOException {
        int max = FollowupSupport.integer(opt, "chr", 22, 1, 22);
        String selection = opt.getOrDefault("select", "ALL");
        var chr = new TreeSet<Integer>();
        if (Set.of("ALL","ODD","EVEN").contains(selection)) {
            for (int i = 1; i <= max; i++)
                if (selection.equals("ALL") || selection.equals(i % 2 == 1 ? "ODD" : "EVEN")) chr.add(i);
        } else {
            for (String field : selection.split(",", -1)) {
                int x = positive(field, "selected chromosome");
                if (x > max || !chr.add(x)) throw new IOException("Specify distinct chromosomes in 1.." + max);
            }
        }
        if (chr.isEmpty()) throw new IOException("Empty chromosome selection");
        return List.copyOf(chr);
    }

    private static List<Spec> specifications(Pin spec, List<Pin> pins) throws IOException {
        String[] header = {"trait","file","sample_prevalence","population_prevalence"};
        var names = new HashSet<String>();
        var data = new ArrayList<Spec>();
        try (var table = open(spec.path(), header)) {
            if (!table.getHeaderNames().equals(List.of(header))) throw new IOException("Use the exact trait manifest header in --help");
            for (CSVRecord r : table) {
                String name = field(r,"trait");
                if (!name.matches("[A-Za-z][A-Za-z0-9_]{0,63}") || Set.of("SNP","Gene").contains(name) || !names.add(name))
                    throw new IOException("Require unique simple trait identifiers other than SNP and Gene. Check " + name);
                String p = field(r,"sample_prevalence"), k = field(r,"population_prevalence");
                if (p.equals("NA") != k.equals("NA")) throw new IOException("Supply both prevalences or two NA fields for " + name);
                LdscLiability scale = p.equals("NA") ? LdscLiability.quantitative()
                        : LdscLiability.binary(number(p,"sample prevalence"), number(k,"population prevalence"));
                Pin file = Pin.read(spec.path().getParent().resolve(field(r,"file")).normalize());
                pins.add(file);
                data.add(new Spec(name, file, scale));
            }
        }
        if (data.size() < 2 || data.size() > 64) throw new IOException("Provide 2 to 64 traits");
        return data;
    }

    private static Map<String,Score> scores(Path path, int chr, List<Pin> pins, Set<String> seen) throws IOException {
        pins.add(Pin.read(path));
        var result = new LinkedHashMap<String,Score>();
        try (var rows = open(path, "CHR","SNP","BP","L2")) {
            if (!Set.of("CHR","SNP","BP","L2","CM","MAF").containsAll(rows.getHeaderNames()))
                throw new IOException("Use single-annotation LD scores with only L2 in " + path);
            for (CSVRecord row : rows) {
                String id = field(row,"SNP");
                if (id.equals("NA") || !seen.add(id)) throw new IOException("Missing or duplicate reference SNP " + id);
                if (positive(field(row,"CHR"),"CHR") != chr) throw new IOException("Wrong chromosome for " + id + " in " + path);
                result.put(id, new Score(positive(field(row,"BP"),"BP"), number(field(row,"L2"),"L2")));
            }
        }
        if (result.isEmpty()) throw new IOException("Empty reference shard " + path);
        return result;
    }

    private static Counts readTrait(Spec spec, Trait t, Map<String,Integer> index, List<Marker> markers,
                                    byte[] alleles, double threshold) throws IOException {
        int rows = 0, missing = 0, unmatched = 0;
        double maxN = 0;
        byte[] coding = new byte[alleles.length];
        try (var table = open(spec.file.path(), "SNP","A1","A2","N","Z")) {
            for (CSVRecord row : table) {
                rows++;
                if (!row.isConsistent()) throw new IOException("Wrong field count at row " + rows + " of " + spec.name);
                if (incomplete(row)) {
                    missing++;
                    continue;
                }
                String id = row.get("SNP");
                Integer pos = index.get(id);
                if (pos == null) {
                    unmatched++;
                    continue;
                }
                int k = pos;
                if (coding[k] != 0) throw new IOException("Duplicate matched SNP " + id + " in " + spec.name);
                int a = base(row.get("A1")), b = base(row.get("A2"));
                if (a == b) throw new IOException("Identical alleles for " + id + " in " + spec.name);
                coding[k] = (byte)(a * 8 + b);
                t.n()[k] = number(field(row,"N"),"N");
                if (t.n()[k] <= 0) throw new IOException("Nonpositive sample size for " + id);
                t.z()[k] = number(field(row,"Z"),"Z");
                maxN = Math.max(maxN, t.n()[k]);
            }
        }
        int retained = 0, filtered = 0, palindromes = 0;
        double cutoff = Double.isNaN(threshold) ? Math.max(80, maxN * .001) : threshold;
        for (int k = 0; k < coding.length; k++) {
            if (coding[k] == 0) continue;
            if (t.z()[k] * t.z()[k] > cutoff) {
                filtered++;
                continue;
            }
            if (alleles[k] == 0) alleles[k] = coding[k];
            int a = coding[k] / 8, b = coding[k] % 8;
            if (coding[k] == alleles[k]) t.sign()[k] = 1;
            else if (b * 8 + a == alleles[k]) t.sign()[k] = -1;
            else throw new IOException("Incompatible allele pair for " + markers.get(k).id + " in " + spec.name
                        + ". Harmonize both alleles to the same strand and reference");
            if (a + b == 5) palindromes++;
            retained++;
        }
        return new Counts(spec.name, rows, missing, unmatched, cutoff, filtered, retained, palindromes, spec.scale.factor());
    }

    private static boolean incomplete(CSVRecord row) {
        for (String value : row) if (value.isBlank() || value.equals("NA")) return true;
        return false;
    }

    private static int base(String value) throws IOException {
        return switch (value) {
            case "A" -> 1;
            case "C" -> 2;
            case "G" -> 3;
            case "T" -> 4;
            default -> throw new IOException("Require uppercase single-base A1 and A2. Check " + value);
        };
    }
}
