/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.StudyRareSupport.Variant;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human reference population annotations, with explicit allele keys and release-specific INFO tags. */
final class PopulationFrequency {
    private PopulationFrequency() {}

    record Panel(String name, String source, String release, Path vcf, Path index,
                 String ac, String an, String af) {}

    // Preserve exact integer ratios and reported decimals for comparisons at thresholds.
    record Fraction(BigDecimal num, BigDecimal den) {
        static Fraction of(BigDecimal value) { return new Fraction(value, BigDecimal.ONE); }
        Fraction minor() { return new Fraction(num.min(den.subtract(num)), den); }
        int compare(BigDecimal limit) { return num.compareTo(den.multiply(limit)); }
        @Override public String toString() {
            return num.divide(den, MathContext.DECIMAL128).stripTrailingZeros().toString();
        }
    }

    record Hit(String filter, Long ac, Long an, Fraction af, String status, boolean multi) {
        static Hit missing(String status) { return new Hit(".", null, null, null, status, false); }
        boolean usable() { return status.equals("OK"); }
    }

    static BigDecimal probability(String raw, String field) throws IOException {
        try {
            if (raw.length() <= 128) {
                var x = new BigDecimal(raw);
                if (x.scale() >= -1000 && x.scale() <= 1000 && x.signum() >= 0 && x.compareTo(BigDecimal.ONE) <= 0)
                    return x;
            }
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a decimal in [0,1] for " + field + ". Check the input or VCF INFO definition");
    }

    private static String token(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        if (s.length() > 256 || s.chars().anyMatch(Character::isISOControl) || !s.equals(s.strip()))
            throw new IOException("Check spacing and length of " + name + " in panel specification");
        return s;
    }

    private static List<Panel> panels(Path file, String build) throws IOException {
        var list = new ArrayList<Panel>();
        var labels = new HashSet<String>();
        var indexes = new HashMap<Path, Optional<Path>>();
        try (var in = open(file, "population","source","release","genome_build","vcf","index","ac","an","af")) {
            for (var r : in) {
                String name = token(r,"population");
                if (!name.matches("[A-Za-z][A-Za-z0-9_.-]{0,63}") || !labels.add(name))
                    throw new IOException("Require one panel per distinct population. Check " + name);
                if (!build.equals(field(r,"genome_build")))
                    throw new IOException("Panel and study builds differ at " + name + ". Harmonize before lookup");
                Path vcf = file.resolveSibling(field(r,"vcf")).normalize();
                String index = field(r,"index");
                Path tbi = index.equals(".") ? null : file.resolveSibling(index).normalize();
                var prior = indexes.putIfAbsent(vcf, Optional.ofNullable(tbi));
                if (prior != null && !prior.equals(Optional.ofNullable(tbi)))
                    throw new IOException("Use one consistent index for each VCF");
                String ac = token(r,"ac"), an = token(r,"an"), af = token(r,"af");
                if (ac.equals(".") != an.equals(".") || ac.equals(".") && af.equals("."))
                    throw new IOException("Specify paired AC and AN fields, AF, or both for " + name);
                var tags = new HashSet<String>();
                for (String tag : List.of(ac, an, af))
                    if (!tag.equals(".") && (!tag.matches("[A-Za-z_][A-Za-z0-9_.]*") || !tags.add(tag)))
                        throw new IOException("Check INFO field names for " + name);
                list.add(new Panel(name,token(r,"source"),token(r,"release"),vcf,tbi,ac,an,af));
            }
        }
        if (list.isEmpty()) throw new IOException("Specify at least one population panel");
        return list;
    }

    static void run(Pin input, Path dir, Map<String,String> o, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String profile = FollowupSupport.required(o,"profile");
        manifest.put("profile",profile);
        if (profile.equals("r037")) {
            if (List.of("panels","build","max-af","relation").stream().anyMatch(o::containsKey))
                throw new IOException("For r037 supply only the original supplementary workbook and output path");
            PopulationR037.run(input,dir,manifest,warnings);
            return;
        }
        if (!Set.of("annotate","r048").contains(profile))
            throw new IOException("Choose --profile annotate, r048 or r037");
        String build = FollowupSupport.required(o,"build");
        if (!Set.of("GRCh37","GRCh38").contains(build)) throw new IOException("Choose --build GRCh37 or GRCh38");
        Pin config = input(o,"panels");
        manifest.put("genome_build",build);
        manifest.put("panels_sha256",config.sha256());
        var panels = panels(config.path(),build);
        var screen = new PopulationScreen(o, panels, manifest);
        var variants = new LinkedHashMap<Variant,PopulationScreen.Study>();
        try (var in = open(input.path(),"variant_id")) {
            for (var row : in) {
                String id = field(row,"variant_id");
                if (!id.matches("(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT):[1-9][0-9]*:[ACGT]+:[ACGT]+"))
                    throw new IOException("Supply normalized CHROM:POS:REF:ALT keys for chromosomes 1-22, X, Y or MT");
                var variant = Variant.parse(id);
                if (row.isMapped("genome_build") && !field(row,"genome_build").equals(build))
                    throw new IOException("Query build mismatch at " + id);
                if (variants.containsKey(variant)) throw new IOException("Duplicate query variant " + id);
                variants.put(variant,screen.study(row,variant));
            }
        }
        if (variants.isEmpty()) throw new IOException("No query variants. Check variant_id");
        manifest.put("variants",variants.size());
        manifest.put("populations",panels.size());
        var data = PopulationVcf.lookup(variants.keySet(),panels,build,manifest);
        var statuses = new TreeMap<String,Long>();
        try (var out = output(dir,"frequencies.tsv","variant_id","population","allele_count","allele_number",
                "filter","genome_build","alt_frequency","status","source","release","ac_tag","an_tag","af_tag",
                "multiallelic")) {
            for (var variant : variants.keySet()) {
                for (Panel p : panels) {
                    Hit hit = data.get(p.name()).get(variant);
                    statuses.merge(hit.status(),1L,Long::sum);
                    out.printRecord(variant.toString(),p.name(),hit.ac()==null ? "." : hit.ac(),
                            hit.an()==null ? "." : hit.an(),hit.filter(),build,hit.af()==null ? "." : hit.af(),
                            hit.status(),p.source(),p.release(),p.ac(),p.an(),p.af(),hit.multi());
                }
            }
        }
        manifest.put("frequency_statuses",statuses);
        long unavailable = (long) variants.size()*panels.size() - statuses.getOrDefault("OK",0L);
        if (unavailable > 0) warnings.add("WARNING. " + unavailable + " population observations unavailable or filtered. "
                + "Review frequencies.tsv for missing fields, filters, allele mismatches and panel coverage. "
                + "Never assign zero to an unmatched allele.");
        if (panels.stream().anyMatch(p -> p.ac().equals(".")))
            warnings.add("WARNING. Frequency-only fields provide no allele counts. Supply matching AC and AN tags "
                    + "before using these populations in a count-based mask.");
        screen.write(dir,variants,data,manifest,warnings);
        config.check();
    }
}
