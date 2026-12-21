/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** PLINK 1.9 --het on preselected diploid, autosomal hard calls. */
final class PlinkHet {
    static final Set<String> ALLOWED = Set.of("task", "options-file", "bfile", "out", "keep",
            "nonfounders", "small-sample", "sd", "cutoff", "boundary", "groups");
    static final String HELP = """
            plink-tools --task het --bfile PREFIX --out NEW [--keep FID_IID_FILE]
              [--nonfounders true|false] [--small-sample true|false]
              [--sd sample|population --cutoff POSITIVE [--boundary strict|inclusive] [--groups TSV]]
              Native Java PLINK 1.9 autosomes 1..22. Supply a preselected BED/BIM/FAM.
              Frequencies use retained founders by default. Small-sample always uses founders.
              Optional groups TSV header FID IID GROUP, one tab-separated row per retained pair.
              Groups affect the HET_RATE screen only. Strict flags absolute Z above cutoff.
              Read het.tsv, WARNINGS.md and any screen.tsv and groups.tsv. Review flags manually.
              Exit 3 skips missing inputs or no usable data. Exit 2 requires input or option fixes.
            """;
    private static final Pattern AUTOSOME = Pattern.compile("[1-9]|1[0-9]|2[0-2]");

    private final int[] selected;
    private final boolean[] reference;
    private final boolean small;
    private final int[] called;
    private final int[] het;
    private final double[] missing;
    private double expected;
    private int used, noCalls, fixed, noFounders;

    private PlinkHet(List<PlinkBedDataset.Sample> samples, int[] selected, boolean small, boolean all) {
        this.selected = selected;
        this.small = small;
        reference = new boolean[selected.length];
        for (int i = 0; i < selected.length; i++)
            reference[i] = (!small && all) || samples.get(selected[i]).founder();
        called = new int[selected.length];
        het = new int[selected.length];
        missing = new double[selected.length];
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return execute("plink-tools", "het", opts, out, err, (dir, manifest, warnings) -> {
            PlinkToolsCli.validateOptions(opts, ALLOWED);
            if (parsed.recipeSha256() != null) manifest.put("options_file_sha256", parsed.recipeSha256());
            boolean small = PhmTables.flag(opts, "small-sample", false);
            boolean all = PhmTables.flag(opts, "nonfounders", false);
            boolean screen = opts.containsKey("sd") && opts.containsKey("cutoff");
            if (!screen && (opts.containsKey("groups") || opts.containsKey("boundary")
                    || opts.containsKey("sd") || opts.containsKey("cutoff")))
                throw new IOException("Supply both --sd and --cutoff for a heterozygosity screen");
            manifest.put("small_sample", small);
            manifest.put("frequency_population", all && !small ? "all" : "founders");
            if (small && all) warnings.add("Small-sample uses founders even with --nonfounders true. Check the pedigree.");
            var prefix = Path.of(required(opts, "bfile")).toAbsolutePath().normalize();
            var pins = new ArrayList<Pin>();
            for (String ext : List.of("bed", "bim", "fam")) {
                var pin = Pin.read(Path.of(prefix + "." + ext));
                manifest.put(ext + "_sha256", pin.sha256());
                pins.add(pin);
            }
            try (var bed = PlinkBedDataset.open(prefix, Set.of())) {
                int[] selected = PlinkProfileInputs.cohort(bed.samples(), opts, manifest, warnings);
                var scan = new PlinkHet(bed.samples(), selected, small, all);
                scan.read(bed, pins.get(1).path(), manifest, warnings);
                double[] rates = scan.report(dir, bed.samples(), manifest, warnings);
                if (screen) PlinkHetScreen.write(dir, opts, manifest, warnings, bed.samples(), selected, rates);
            }
            for (var pin : pins) pin.check();
            warnings.add("Protect individual reports. Check ancestry, founder frequencies, missing calls "
                    + "and LD pruning before interpreting F. HET_RATE is the observed fraction among "
                    + "informative calls. No samples were removed by the screen.");
        });
    }

    private void read(PlinkBedDataset bed, Path bim, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        long ordinal = 0;
        int unresolved = 0;
        try (var in = textReader(bim)) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                var v = PlinkProfileInputs.SPACE.split(line.strip());
                if (v.length != 6 || !AUTOSOME.matcher(v[0]).matches() || Long.parseLong(v[3]) < 0)
                    throw new IOException("Use autosomes 1..22 and nonnegative positions at BIM row " + (ordinal + 1));
                if (v[4].equalsIgnoreCase(v[5]) && !unknown(v[4]))
                    throw new IOException("Identical allele labels at BIM row " + (ordinal + 1));
                if (unknown(v[4]) || unknown(v[5])) unresolved++;
                observe(bed.readPackedRow(ordinal++));
            }
        }
        if (ordinal != bed.variantCount()) throw new IOException("BIM row count changed");
        manifest.put("samples", selected.length);
        manifest.put("variants", ordinal);
        manifest.put("informative", used);
        manifest.put("monomorphic", fixed);
        manifest.put("all_missing", noCalls);
        manifest.put("called_without_reference", noFounders);
        manifest.put("unresolved_alleles", unresolved);
        if (unresolved != 0) warnings.add(unresolved + " variants have missing allele labels. "
                + "Check the BIM. Only raw zygosity codes were used.");
        if (noFounders != 0) warnings.add(noFounders + " called variants have no founder calls. "
                + (small ? "Excluded by small-sample." : "PLINK 1.9 uses frequency 0.5 for these sites.")
                + " Review the pedigree and retained sample list.");
        if (used == 0) throw new Unavailable("No informative autosomal variants. Check founder calls and marker selection");
    }

    private static boolean unknown(String a) {
        return "0".equals(a) || ".".equals(a);
    }

    private static int code(byte[] row, int i) {
        return (row[i >> 2] >> ((i & 3) * 2)) & 3;
    }

    private void observe(byte[] row) {
        int n = 0, a2 = 0;
        boolean any = false;
        for (int i = 0; i < selected.length; i++) {
            int c = code(row, selected[i]);
            if (c == 1) continue;
            any = true;
            if (reference[i]) {
                n += 2;
                a2 += c == 3 ? 2 : c == 2 ? 1 : 0;
            }
        }
        if (!any) { noCalls++; return; }
        if (n == 0) {
            noFounders++;
            if (small) return;
        } else if (a2 == 0 || a2 == n) {
            // At most one million samples, so nonzero frequencies always exceed 1e-8.
            fixed++;
            return;
        }
        double p = n == 0 ? 0.5 : (double) a2 / n;
        double hom = small ? 1 - 2 * (1 - p) * a2 / (n - 1) : 1 - 2 * p * (1 - p);
        used++;
        expected += hom;
        for (int i = 0; i < selected.length; i++) {
            int c = code(row, selected[i]);
            if (c == 1) missing[i] += hom;
            else {
                called[i]++;
                if (c == 2) het[i]++;
            }
        }
    }

    private double[] report(Path dir, List<PlinkBedDataset.Sample> samples, Map<String,Object> manifest,
                            List<String> warnings) throws IOException {
        double[] rates = new double[selected.length];
        int empty = 0;
        try (var table = output(dir, "het.tsv", "FID", "IID", "O(HOM)", "E(HOM)", "N(NM)", "F", "HET_RATE", "STATUS")) {
            for (int i = 0; i < selected.length; i++) {
                var s = samples.get(selected[i]);
                int n = called[i];
                if (n == 0) {
                    empty++;
                    rates[i] = Double.NaN;
                    table.printRecord(s.familyId(), s.individualId(), 0, 0, 0, "NA", "NA", "NO_CALLS");
                } else {
                    double e = expected - missing[i];
                    double denom = n - e;
                    if (!(denom > 0)) throw new IOException("Unresolved expected heterozygosity. Check sample coverage");
                    rates[i] = (double) het[i] / n;
                    table.printRecord(s.familyId(), s.individualId(), n - het[i], e, n, (denom - het[i]) / denom,
                            rates[i], "OK");
                }
            }
        }
        if (empty != 0) warnings.add(empty + " samples have no informative calls. Check coverage and exclude NA rates from analysis.");
        manifest.put("samples_without_calls", empty);
        return rates;
    }
}
