/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.*;

final class LdlinkrProxy {
    private LdlinkrProxy() {}

    private static final Pattern QUERY = Pattern.compile("rs[0-9]+|chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT):[1-9][0-9]*");
    private static final String HELP = """
            ldlinkr proxy --input PHASED.vcf[.gz] --panel IGSR.panel --population EUR[+CHB] --query rsID|chrN:POS
                          --build grch37|grch38|grch38_high_coverage [--window BP] [--rank r2|d]
                          [--r2-gt F] --out NEW_DIRECTORY
            The window extends 500000 bp in either direction by default (range 0..1000000 inclusive).
            The output includes the query itself and proxies with raw R2 >0.01. The optional downstream
            --r2-gt also requires the four-decimal reported R2 of each proxy to exceed F.
            Supply a complete phased reference region, exact population sample roster and matching build.
            """;

    private record Result(LdlinkrProxyVcf.Marker marker, LdlinkrProxyStats stats, int distance, boolean query) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input","panel","population","query","build","window","rank","r2-gt","out"));
            return VariantScoreAnalysis.execute("LDlinkR", "proxy", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See ldlinkr proxy --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path vcf = Path.of(required(opts, "input")), panel = Path.of(required(opts, "panel"));
        String pop = required(opts, "population"), query = required(opts,"query"), build = required(opts,"build");
        String rank = opts.getOrDefault("rank","r2");
        if (!Set.of("grch37","grch38","grch38_high_coverage").contains(build))
            throw new IOException("Choose grch37, grch38 or grch38_high_coverage for the supplied VCF");
        if (!QUERY.matcher(query).matches()) throw new IOException("Use an exact rsID or chrN:positive-position for --query");
        if (!rank.equals("r2") && !rank.equals("d")) throw new IOException("Select --rank r2 or d");
        int radius = integer(opts,"window",500000,0,1000000);
        BigDecimal threshold = null;
        if (opts.containsKey("r2-gt")) {
            threshold = new BigDecimal(opts.get("r2-gt"));
            if (threshold.signum() < 0 || threshold.compareTo(BigDecimal.ONE) > 0)
                throw new IOException("--r2-gt must be between 0 and 1");
        }
        String panelHash = hash(panel);
        var before = Files.readAttributes(vcf, java.nio.file.attribute.BasicFileAttributes.class);
        LdlinkrProxyVcf.Site index = null;
        String[] header;
        int[] selection;
        try (var input = new LdlinkrProxyVcf(vcf, panel, pop, build)) {
            header = input.names;
            selection = input.selected;
            LdlinkrProxyVcf.Marker candidate;
            while ((candidate = input.next()) != null) {
                if (!candidate.matches(query)) continue;
                if (index != null) throw new IOException("Query identifies multiple VCF records: " + query);
                if (!candidate.biallelic()) throw new IOException("Query must be a biallelic VCF record admitted by LDproxy: " + query);
                index = input.decode(candidate);
            }
        }
        if (index == null) throw new VariantScoreAnalysis.Unavailable("Query " + query + " is absent from the selected reference VCF");
        LdlinkrProxyVcf.Marker marker = index.variant();
        LdlinkrProxyStats self = LdlinkrProxyVcf.compare(index, index);
        if (Double.isNaN(self.r2())) throw new IOException("Query is monomorphic or has no called alleles in " + pop);
        ArrayList<Result> results = new ArrayList<>();
        int unsupported = 0, undefined = 0, inWindow = 0, passed = 0, duplicateQuery = 0;
        try (var input = new LdlinkrProxyVcf(vcf, panel, pop, build)) {
            if (!Arrays.equals(header, input.names) || !Arrays.equals(selection, input.selected))
                throw new IOException("VCF sample roster or population selection changed between passes");
            LdlinkrProxyVcf.Marker proxy;
            while ((proxy = input.next()) != null) {
                int distance = proxy.position() - marker.position();
                if (!marker.chromosome().equals(proxy.chromosome()) || Math.abs(distance) > radius) continue;
                inWindow++;
                if (proxy.matches(query)) { duplicateQuery++; continue; }
                if (!proxy.biallelic()) { unsupported++; continue; }
                LdlinkrProxyStats stats = LdlinkrProxyVcf.compare(index,input.decode(proxy));
                if (Double.isNaN(stats.r2())) { undefined++; continue; }
                if (stats.r2() <= 0.01) continue;
                passed++;
                if (threshold == null || LdlinkrProxyStats.displayed(stats.r2()).compareTo(threshold) > 0)
                    results.add(new Result(proxy, stats, distance, false));
            }
        }
        var after = Files.readAttributes(vcf, java.nio.file.attribute.BasicFileAttributes.class);
        if (duplicateQuery != 1 || !panelHash.equals(hash(panel)) || before.size() != after.size()
                || !before.lastModifiedTime().equals(after.lastModifiedTime()) || !java.util.Objects.equals(before.fileKey(),after.fileKey()))
            throw new IOException("VCF or sample panel changed during analysis");
        results.sort(Comparator.<Result>comparingDouble(r -> rank.equals("d") ? Math.abs(r.stats.signedDprime()) : r.stats.r2())
                .reversed().thenComparingInt(r -> Math.abs(r.distance)));
        results.add(0, new Result(marker, self, 0, true));
        write(dir.resolve("proxy.tsv"), results, marker, query);
        if (unsupported > 0) warnings.add("Excluded " + unsupported + " multiallelic, invalid or END-containing records in the reference window.");
        if (undefined > 0) warnings.add("Excluded " + undefined + " proxies with a constant allele or no jointly observed chromosomes. "
                + "Check the selected population, calls and phase.");
        manifest.put("source_statistic", "NCI LDproxy_sub.py LD_calcs, 7ad5257acb1026cb62c3322b824de849a63153e3");
        manifest.put("genome_build", build);
        manifest.put("reference_population", pop);
        manifest.put("panel_sha256", panelHash);
        manifest.put("selected_samples", selection.length);
        manifest.put("query_coordinate", marker.coordinate());
        manifest.put("window_bp_each_direction", radius);
        manifest.put("records_in_window", inWindow);
        manifest.put("unsupported_records", unsupported);
        manifest.put("undefined_proxies", undefined);
        manifest.put("proxies_with_raw_r2_gt_0_01", passed);
        manifest.put("proxies_returned", results.size()-1);
        manifest.put("annotations", "VCF variant identities and alleles only; no dbSNP, FORGEdb or RegulomeDB lookup");
    }

    private static void write(Path output, List<Result> results, LdlinkrProxyVcf.Marker query, String requested)
            throws IOException {
        try (var writer = Files.newBufferedWriter(output)) {
            writer.write("RS_Number\tCoord\tAlleles\tMAF\tDistance\tDprime\tR2\tCorrelated_Alleles\tH00\tH01\tH10\tH11"
                    + "\tN_HAPLOTYPES\tMAF_FULL\tDPRIME_SIGNED_FULL\tDPRIME_FULL\tR2_FULL\tIS_QUERY\tVCF_REF\tVCF_ALT\n");
            for (Result result : results) {
                var site = result.marker;
                var stats = result.stats;
                String ref = site.label(false), alt = site.label(true);
                double dprime = Math.abs(stats.signedDprime());
                String id = result.query && requested.startsWith("rs") ? requested : site.id();
                row(writer, new String[]{id, site.coordinate(), "(" + ref + "/" + alt + ")",
                        LdlinkrProxyStats.displayed(stats.maf()).toPlainString(), Integer.toString(result.distance),
                        LdlinkrProxyStats.displayed(dprime).toPlainString(), LdlinkrProxyStats.displayed(stats.r2()).toPlainString(),
                        stats.correlated(query.label(false),query.label(true),ref,alt), Long.toString(stats.h00()),
                        Long.toString(stats.h01()), Long.toString(stats.h10()), Long.toString(stats.h11()),
                        Long.toString(stats.chromosomes()), Double.toString(stats.maf()), Double.toString(stats.signedDprime()),
                        Double.toString(dprime), Double.toString(stats.r2()), Boolean.toString(result.query),site.ref(),site.alt()});
            }
        }
    }
}
