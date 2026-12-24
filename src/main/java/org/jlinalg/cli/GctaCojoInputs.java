/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.GctaCojo;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Prepared autosomal COJO inputs. Marker dosages count the GWAS effect allele. */
final class GctaCojoInputs {
    private GctaCojoInputs() {}

    record Data(List<GctaCojo.Marker> markers, double variance, Set<String> condition,
                List<Exclusion> excluded) {}
    record Exclusion(String id, String reason) {}
    private record Summary(String a1, String a2, double freq, double beta, double se, double p, double n) {}

    private static final String[] HEADER = {"SNP","A1","A2","freq","b","se","p","N"};
    private static final Pattern SEP = Pattern.compile("[ \\t]+");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern AUTOSOME = Pattern.compile("[1-9]|1[0-9]|2[0-2]");
    private static final int LINE_LIMIT = 16_384;

    static Data read(Map<String,String> options, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        double diff = FollowupSupport.number(options,"diff-freq",0.2);
        if (!(diff > 0 && diff <= 1)) throw new IOException("Use --diff-freq in (0,1]");
        int chr = options.containsKey("chr") ? FollowupSupport.integer(options,"chr",1,1,22) : 0;
        Path prefix = Path.of(FollowupSupport.required(options,"bfile")).toAbsolutePath().normalize();
        Map<String,Pin> pins = new LinkedHashMap<>();
        for (String ext : List.of("bed","bim","fam"))
            pins.put(ext,Pin.read(Path.of(prefix + "." + ext)));
        pins.put("cojo-file",AnalysisFileSupport.input(options,"cojo-file"));
        for (String key : List.of("extract","condition"))
            if (options.containsKey(key)) pins.put(key,AnalysisFileSupport.input(options,key));

        var extract = ids(pins.get("extract"));
        var condition = ids(pins.get("condition"));
        var excluded = new ArrayList<Exclusion>();
        var rows = new LinkedHashMap<String,Summary>();
        double variance = summaries(pins.get("cojo-file").path(),rows,excluded,manifest);
        var selected = intersect(pins.get("bim").path(),rows,extract,chr,excluded,manifest);
        if (selected.isEmpty())
            throw new IOException("No summary IDs in the selected reference. Check chromosome, extraction and IDs");
        var markers = new ArrayList<GctaCojo.Marker>();
        var missingCondition = new LinkedHashSet<>(condition);
        long missingCalls = 0;
        int flipped = 0;
        try (var bed = PlinkBedDataset.open(prefix,selected,PlinkBedDataset.Limits.defaults(),
                PlinkBedDataset.AllelePolicy.QC_ALLOW_MISSING)) {
            int samples = bed.samples().size();
            long budget = Runtime.getRuntime().maxMemory() / 3;
            for (var v : bed.selectedVariants()) {
                Summary r = rows.get(v.id());
                boolean same = r.a1.equalsIgnoreCase(v.allele1()) && r.a2.equalsIgnoreCase(v.allele2());
                boolean flip = r.a1.equalsIgnoreCase(v.allele2()) && r.a2.equalsIgnoreCase(v.allele1());
                if (!v.resolvedAlleles() || (!same && !flip)) {
                    excluded.add(new Exclusion(v.id(),"ALLELE_MISMATCH"));
                    continue;
                }
                if ((markers.size()+1L) * (samples+32L) > budget)
                    throw new IOException("Reference hard calls exceed one third of the Java heap. "
                            + "Use --chr, --extract or a larger heap");
                byte[] calls = new byte[samples];
                byte[] packed = bed.readPackedRow(v);
                int count = 0, sum = 0, observed = 0;
                for (int i = 0; i < samples; i++) {
                    int code = (packed[i/4] >>> (2*(i%4))) & 3;
                    int a1 = switch (code) { case 0 -> 2; case 2 -> 1; case 3 -> 0; default -> -1; };
                    if (a1 < 0) {
                        calls[i] = -1;
                    } else {
                        calls[i] = (byte)(flip ? 2 - a1 : a1);
                        count++;
                        sum += a1;
                        observed |= 1 << a1;
                    }
                }
                if (Integer.bitCount(observed) < 2) {
                    excluded.add(new Exclusion(v.id(),count == 0 ? "NO_REFERENCE_CALLS" : "NO_REFERENCE_VARIATION"));
                    continue;
                }
                double freq = sum / (2.0 * count);
                if (flip) freq = 1 - freq;
                if (Math.abs(freq - r.freq) >= diff) {
                    excluded.add(new Exclusion(v.id(),"FREQUENCY_DIFFERENCE"));
                    continue;
                }
                markers.add(new GctaCojo.Marker(v.id(),Integer.parseInt(v.chromosome()),v.position(),
                        r.a1,r.a2,r.freq,r.beta,r.se,r.p,r.n,freq,calls));
                missingCondition.remove(v.id());
                missingCalls += samples - count;
                if (flip) flipped++;
            }
            manifest.put("reference_samples",samples);
            manifest.put("reference_variants",bed.variantCount());
        }
        var hashes = new LinkedHashMap<String,String>();
        for (var e : pins.entrySet()) {
            Pin pin = e.getValue();
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                throw new IOException("COJO input changed during analysis. Restore " + pin.path());
            pin.check();
            hashes.put(e.getKey(),pin.sha256());
        }
        manifest.put("input_sha256",hashes);
        manifest.put("summary_rows",rows.size());
        manifest.put("phenotypic_variance",variance);
        manifest.put("retained_variants",markers.size());
        manifest.put("effect_allele_reversals",flipped);
        manifest.put("missing_retained_calls",missingCalls);
        manifest.put("diff_freq",diff);
        var reasons = new TreeMap<String,Integer>();
        for (var e : excluded) reasons.merge(e.reason,1,Integer::sum);
        manifest.put("exclusions",reasons);
        if (!excluded.isEmpty()) warnings.add("Excluded " + excluded.size() + " summary variants " + reasons
                + ". Check identifier overlap, allele pairs and reference frequencies.");
        if (missingCalls > 0) warnings.add("Missing reference calls in retained markers: " + missingCalls
                + ". Check call rates and the suitability of the LD panel.");
        if (!missingCondition.isEmpty())
            throw new IOException("Every --condition ID must survive matching and QC. Check "
                    + missingCondition.stream().limit(10).toList());
        if (markers.isEmpty())
            throw new IOException("No usable summary and reference overlap. Check filters and exclusions " + reasons);
        return new Data(List.copyOf(markers),variance,Set.copyOf(condition),List.copyOf(excluded));
    }

    private static Set<String> ids(Pin pin) throws IOException {
        if (pin == null) return Set.of();
        Set<String> ids = new LinkedHashSet<>();
        long retained = 0;
        try (var in = GenomicsemData.reader(pin.path())) {
            for (String line; (line = GenomicsemData.line(in,LINE_LIMIT)) != null;) {
                if (line.isBlank()) continue;
                String id = line.strip();
                retained += 128L + 2L * id.length();
                if (retained > Runtime.getRuntime().maxMemory() / 16)
                    throw new IOException("COJO SNP list exceeds the heap budget. Reduce the list or increase the heap");
                if (!validId(id) || !ids.add(id))
                    throw new IOException("Expected one unique SNP ID per line in " + pin.path());
            }
        }
        if (ids.isEmpty()) throw new IOException("No SNP IDs supplied in " + pin.path());
        return ids;
    }

    private static boolean missing(String s) { return s.equals("NA") || s.equals("."); }

    private static boolean validId(String id) {
        return !id.isBlank() && !missing(id)
                && id.chars().noneMatch(c -> Character.isISOControl(c) || Character.isWhitespace(c)
                        || Character.isSpaceChar(c) || c == '"');
    }

    private static double value(String[] f, int i) throws IOException {
        if (DECIMAL.matcher(f[i]).matches()) {
            double x = Double.parseDouble(f[i]);
            if (Double.isFinite(x)) return x;
        }
        throw new IOException("Invalid summary " + HEADER[i] + " for " + f[0]);
    }

    /** Estimate Vp across the full usable summary before reference, frequency or locus filtering. */
    private static double summaries(Path file, Map<String,Summary> rows, List<Exclusion> excluded,
                                    Map<String,Object> manifest) throws IOException {
        double[] variances = new double[1024];
        int count = 0;
        long retained = 0;
        try (var in = GenomicsemData.reader(file)) {
            String header = GenomicsemData.line(in,LINE_LIMIT);
            if (header == null || !Arrays.equals(SEP.split(header.strip()),HEADER))
                throw new IOException("Expected COJO columns SNP A1 A2 freq b se p N in that order");
            for (String line; (line = GenomicsemData.line(in,LINE_LIMIT)) != null;) {
                if (line.isBlank()) continue;
                retained += 512L + 2L * line.length();
                if (retained > Runtime.getRuntime().maxMemory() / 3)
                    throw new IOException("COJO summary metadata exceed the heap budget. Increase the Java heap");
                String[] f = SEP.split(line.strip());
                if (f.length != HEADER.length || !validId(f[0]) || rows.containsKey(f[0]))
                    throw new IOException("Check COJO row " + (rows.size()+2) + " for eight fields and a unique SNP ID");
                String id = f[0];
                rows.put(id,null);
                if (missing(f[3]) || missing(f[4]) || missing(f[5]) || missing(f[6]) || missing(f[7])
                        || f[5].equals("0")) {
                    excluded.add(new Exclusion(id,"MISSING_SUMMARY"));
                    continue;
                }
                double freq = value(f,3), beta = value(f,4), se = value(f,5), p = value(f,6), n = value(f,7);
                if (freq < 0 || freq > 1 || !(se > 0) || p < 0 || p > 1 || n < 10)
                    throw new IOException("Check freq, positive SE, P and sample size N >= 10 for " + id);
                double h = 2 * freq * (1 - freq);
                double vp = h * n * se * se + h * beta * beta * n / (n - 1);
                if (!Double.isFinite(vp)) throw new IOException("Nonfinite variance estimate for " + id);
                if (count == variances.length) variances = Arrays.copyOf(variances,count*2);
                variances[count++] = vp;
                if (freq == 0 || freq == 1) {
                    excluded.add(new Exclusion(id,"MONOMORPHIC_SUMMARY"));
                } else if (!validId(f[1]) || !validId(f[2]) || f[1].equals("0") || f[2].equals("0")
                        || f[1].equalsIgnoreCase(f[2])) {
                    excluded.add(new Exclusion(id,"UNRESOLVED_SUMMARY_ALLELES"));
                } else {
                    rows.put(id,new Summary(f[1].toUpperCase(Locale.ROOT),f[2].toUpperCase(Locale.ROOT),
                            freq,beta,se,p,n));
                }
            }
        }
        if (count == 0) throw new IOException("Supply complete summary rows for COJO variance estimation");
        manifest.put("variance_rows",count);
        Arrays.sort(variances,0,count);
        double a = variances[(count-1)/2], b = variances[count/2];
        double median = a + (b-a)/2;
        if (!(median > 0)) throw new IOException("Estimated median phenotypic variance must be positive");
        return median;
    }

    /** PlinkBedDataset requires exact presence of requested IDs. Determine the overlap first. */
    private static Set<String> intersect(Path bim, Map<String,Summary> rows, Set<String> extract,
                                         int chr, List<Exclusion> excluded, Map<String,Object> manifest)
            throws IOException {
        var selected = new HashSet<String>();
        var outside = new HashSet<String>();
        try (var in = GenomicsemData.reader(bim)) {
            for (String line; (line = GenomicsemData.line(in,LINE_LIMIT)) != null;) {
                if (line.isBlank()) continue;
                String[] f = SEP.split(line.strip());
                if (f.length != 6) throw new IOException("Expected six BIM columns");
                String id = f[1];
                if (rows.get(id) == null || (!extract.isEmpty() && !extract.contains(id))) continue;
                if (selected.contains(id) || outside.contains(id))
                    throw new IOException("Duplicate COJO marker ID in BIM: " + id);
                if (!AUTOSOME.matcher(f[0]).matches() || (chr != 0 && Integer.parseInt(f[0]) != chr))
                    outside.add(id);
                else selected.add(id);
            }
        }
        int omitted = 0;
        for (var entry : rows.entrySet()) {
            if (entry.getValue() == null) continue;
            String id = entry.getKey();
            if (!extract.isEmpty() && !extract.contains(id)) omitted++;
            else if (!selected.contains(id) && !outside.contains(id))
                excluded.add(new Exclusion(id,"ABSENT_FROM_REFERENCE"));
        }
        manifest.put("outside_extract",omitted);
        manifest.put("outside_autosome_filter",outside.size());
        return selected;
    }
}
