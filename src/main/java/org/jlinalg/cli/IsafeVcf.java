/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.vcf.VCFFileReader;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.stats.NumpyRandomState;

final class IsafeVcf {
    private IsafeVcf() {}

    private record Key(int pos, String ref, String alt) {}
    private record Sample(String id, String population) {}
    private record Panel(Map<Key,byte[]> sites, List<String> populations, Set<String> ids) {}
    private record Pair(Key key, byte[] cases, byte[] controls) {}

    private static Map<String,String> sampleFile(Path path) throws IOException {
        var result = new LinkedHashMap<String,String>();
        try (var in = GwasE2gTsv.open(path)) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank() || line.charAt(0) == '#') continue;
                String[] f = line.split("\\t", -1);
                if (f.length != 2 || f[0].isBlank() || f[1].isBlank() || result.putIfAbsent(f[1], f[0]) != null)
                    throw new IOException("Supply unique population<TAB>sample entries in " + path.getFileName());
            }
        }
        if (result.isEmpty()) throw new IOException("Empty sample selection in " + path.getFileName());
        return result;
    }
    private static Panel read(Path path, Path samplePath, IsafeInputs.Region region, String group) throws IOException {
        var selected = samplePath == null ? Map.<String,String>of() : sampleFile(samplePath);
        var rows = new LinkedHashMap<Key,byte[]>();
        var populations = new ArrayList<String>();
        Set<String> ids = new LinkedHashSet<>();
        try (var vcf = new VCFFileReader(path, false)) {
            var samples = new ArrayList<Sample>();
            var headerSamples = vcf.getFileHeader().getGenotypeSamples();
            if (!new HashSet<>(headerSamples).containsAll(selected.keySet()))
                throw new IOException("Check --" + group + "-samples against the VCF sample IDs");
            Iterable<String> order = samplePath == null ? headerSamples : selected.keySet();
            String defaultPopulation = group.equals("case") ? "target" : "nontarget";
            for (String id : order) {
                samples.add(new Sample(id, selected.getOrDefault(id, defaultPopulation)));
                if (!ids.add(id)) throw new IOException("Duplicate VCF sample " + id);
            }
            if (samples.isEmpty()) throw new IOException("No samples in the " + group + " VCF");
            int[] ploidies = new int[samples.size()];
            try (var variants = vcf.isQueryable() ? vcf.query(region.chromosome(), region.start(), region.end()) : vcf.iterator()) {
                int previous = 0;
                while (variants.hasNext()) {
                    var v = variants.next();
                    if (!v.getContig().equals(region.chromosome()) || v.getEnd() < region.start()
                            || v.getStart() > region.end() || !v.isBiallelic()) continue;
                    if (v.getStart() < previous) throw new IOException("Sort the input VCF by position");
                    previous = v.getStart();
                    var key = new Key(previous, v.getReference().getDisplayString(), v.getAlternateAllele(0).getDisplayString());
                    var alleles = new ByteArrayOutputStream();
                    for (int j = 0; j < samples.size(); j++) {
                        Sample sample = samples.get(j);
                        var gt = v.getGenotype(sample.id());
                        if (gt == null || gt.getPloidy() == 0 || (gt.getPloidy() > 1 && !gt.isPhased()))
                            throw new IOException("Supply complete phased GT at " + previous + " for " + sample.id());
                        if (rows.isEmpty()) {
                            ploidies[j] = gt.getPloidy();
                            for (int n = 0; n < ploidies[j]; n++) populations.add(sample.population());
                        } else if (gt.getPloidy() != ploidies[j]) {
                            throw new IOException("Inconsistent ploidy at " + previous + " for " + sample.id());
                        }
                        for (var allele : gt.getAlleles()) {
                            int index = v.getAlleleIndex(allele);
                            if (index != 0 && index != 1) throw new IOException("Supply called biallelic GT at " + previous);
                            alleles.write(index);
                        }
                    }
                    if (rows.putIfAbsent(key, alleles.toByteArray()) != null)
                        throw new IOException("Resolve duplicate chromosome/POS/REF/ALT record at " + previous);
                }
            }
        }
        return new Panel(rows, populations, ids);
    }
    private static Map<Integer,Character> ancestral(Path path, Set<Key> records) throws IOException {
        // A deletion can overlap the requested interval from an earlier position.
        // Fetch just the observed start coordinates, even across a large gap.
        int[] positions = records.stream().mapToInt(Key::pos).distinct().sorted().toArray();
        var bases = new HashMap<Integer,Character>();
        int next = 0;
        long length = 0;
        boolean header = false;
        try (var reader = GwasE2gTsv.open(path)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                if (line.charAt(0) == '>') {
                    if (header) throw new IOException("Supply a single chromosome ancestral FASTA");
                    header = true;
                } else {
                    if (!header) throw new IOException("Missing ancestral FASTA header");
                    line = line.strip();
                    while (next < positions.length && positions[next] <= length + line.length()) {
                        int pos = positions[next++];
                        bases.put(pos, Character.toUpperCase(line.charAt((int)(pos-length-1))));
                    }
                    length += line.length();
                }
            }
        }
        return bases;
    }
    private static void flip(byte[] row) {
        for (int i = 0; i < row.length; i++) row[i] = (byte)(1 - row[i]);
    }
    private static boolean criterion(Pair row, int[] groups, int count) {
        double caseMean = IsafeInputs.ones(row.cases()) / (double)row.cases().length;
        if (caseMean <= 0.9) return false;
        if (row.controls().length > 0 && caseMean - IsafeInputs.ones(row.controls()) / (double)row.controls().length > 0.78)
            return true;
        int[] ones = new int[count], sizes = new int[count];
        int i = 0;
        for (byte[] panel : new byte[][]{row.cases(), row.controls()}) {
            for (byte value : panel) {
                int g = groups[i++];
                ones[g] += value;
                sizes[g]++;
            }
        }
        for (int g = 0; g < count; g++) if (caseMean - (double)ones[g] / sizes[g] > 0.78) return true;
        return false;
    }
    static BitSet sampleControls(int n, int draws, long seed) {
        var selected = new BitSet(n);
        if (n == 0 && draws > 0) throw new IllegalArgumentException("Provide control haplotypes for outgroup sampling");
        var rng = new NumpyRandomState(seed);
        int mask = n < 2 ? 0 : -1 >>> Integer.numberOfLeadingZeros(n - 1);
        for (int i = 0; i < draws; i++) {
            int j;
            do { j = n == 1 ? 0 : rng.nextInt() & mask; } while (j >= n);
            selected.set(j);
        }
        return selected;
    }
    static List<IsafeInputs.Site> load(Map<String,String> o, IsafeInputs.Region region, Map<String,Object> m,
                                       List<String> warnings) throws Exception {
        if (region == null) throw new IOException("Supply --region or --chrom and --center for VCF input");
        Path vcf = IsafeInputs.input(o, "vcf", m);
        Path controls = o.containsKey("control-vcf") ? IsafeInputs.input(o, "control-vcf", m) : null;
        Path selected = o.containsKey("case-samples") ? IsafeInputs.input(o, "case-samples", m) : null;
        Path other = o.containsKey("control-samples") ? IsafeInputs.input(o, "control-samples", m) : null;
        if (other != null && controls == null) throw new IOException("Supply --control-vcf with --control-samples");
        if (controls != null && Files.isSameFile(vcf, controls) && (selected == null || other == null))
            throw new IOException("Supply disjoint --case-samples and --control-samples for a shared VCF");
        Panel cases = read(vcf, selected, region, "case");
        Panel control = controls == null ? new Panel(Map.of(),List.of(),Set.of()) : read(controls, other, region, "control");
        if (!Collections.disjoint(cases.ids(), control.ids())) throw new IOException("Choose disjoint case and control sample IDs");
        var aa = o.containsKey("ancestral-fasta")
                ? ancestral(IsafeInputs.input(o, "ancestral-fasta", m), cases.sites().keySet()) : null;
        if (aa == null) warnings.add("REF was treated as ancestral. Supply --ancestral-fasta for reference-based polarization.");
        var pairs = new ArrayList<Pair>();
        var flipPositions = new HashSet<Integer>();
        int unresolved = 0;
        for (var entry : cases.sites().entrySet()) {
            Key k = entry.getKey();
            byte[] cont = controls == null ? new byte[0] : control.sites().get(k);
            if (cont == null) continue;
            pairs.add(new Pair(k, entry.getValue(), cont));
            if (aa != null) {
                Character base = aa.get(k.pos());
                if (base == null) throw new IOException("Ancestral FASTA does not reach VCF position " + k.pos());
                boolean snp = k.ref().length() == 1 && k.alt().length() == 1;
                if (snp && k.alt().charAt(0) == base) flipPositions.add(k.pos());
                else if (!snp || k.ref().charAt(0) != base) unresolved++;
            }
        }
        if (unresolved > 0) warnings.add(unresolved + " records lack a matching ancestral SNP allele. Reviewed position-based flips follow upstream iSAFE.");
        var populations = new ArrayList<>(cases.populations());
        populations.addAll(control.populations());
        var labels = new HashMap<String,Integer>();
        int[] groups = populations.stream().mapToInt(p -> labels.computeIfAbsent(p, x -> labels.size())).toArray();
        boolean needed = false;
        for (Pair row : pairs) {
            if (flipPositions.contains(row.key().pos())) { flip(row.cases()); flip(row.controls()); }
            if (!needed) needed = criterion(row, groups, labels.size());
        }
        boolean force = IsafeInputs.flag(o, "force-random");
        double rate = Double.parseDouble(o.getOrDefault("control-rate", "0.1"));
        if (!(rate >= 0 && rate < 1)) throw new IOException("Use --control-rate in [0,1)");
        double target = needed || force ? Math.rint(rate / (1 - rate) * cases.populations().size()) : 0;
        if (controls == null && (force || target > 0)) throw new IOException("Supply --control-vcf for the requested or frequency-triggered outgroup sampling");
        if (target > Integer.MAX_VALUE) throw new IOException("Reduce --control-rate to a representable sample size");
        long seed = Long.parseLong(o.getOrDefault("seed", "0"));
        BitSet chosen = sampleControls(control.populations().size(), (int)target, seed);
        m.put("case_biallelic_records",cases.sites().size()); m.put("matched_records",pairs.size());
        m.put("ancestral_flip_positions",flipPositions.size()); m.put("unresolved_ancestral_records",unresolved);
        m.put("case_haplotypes",cases.populations().size()); m.put("available_control_haplotypes",control.populations().size());
        m.put("mddaf_triggered",needed); m.put("control_sampling_seed",seed);
        m.put("control_draws",(int)target); m.put("distinct_control_haplotypes",chosen.cardinality());
        var result = new ArrayList<IsafeInputs.Site>();
        for (Pair row : pairs) {
            byte[] h = Arrays.copyOf(row.cases(), row.cases().length + chosen.cardinality());
            int j = row.cases().length;
            for (int idx = chosen.nextSetBit(0); idx >= 0; idx = chosen.nextSetBit(idx + 1)) h[j++] = row.controls()[idx];
            result.add(new IsafeInputs.Site(row.key().pos(), h));
        }
        return result;
    }
}
