/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.genetics.PlinkBedDataset;

final class PlinkClumpCli {
    private PlinkClumpCli() {}

    private static final String HELP = """
            plink-clump (--bfile PANEL | --ld-panels PANELS.tsv) --input FILE[,FILE...] --out NEW
              [--snp-field SNP] [--p-field P] [--extract IDS] [--keep FID_IID]
              [--p1 0.0001] [--p2 0.01] [--kb 250] [--r2 0.5]
              [--allow-overlap true|false] [--index-first true|false]
              [--compare-plink GENETICS_PLINK19] [--timeout-seconds 3600]
            Native PLINK 1.9 standard clump reports for human autosomal diploid BED sets.
            Supply ancestry-matched PLINK .bed/.bim/.fam and whitespace reports with headers.
            Keep exact marker IDs. Use .gz for compressed reports. Sort BED sets by position.
            --keep takes two headerless FID IID columns. --extract takes one ID per line.
            Only founders contribute to BED LD. Index P <= p1. Require haplotype r² > r2.
            --ld-panels columns in order: panel, bfile, keep, pairs. Use NA for unused paths.
            Report membership if any panel passes. See docs/literature/plink-panel-ld.md.
            The default distance is strictly under 250 kb. SP2 lists only members with P < p2.
            P076 European analysis settings use --p1 0.01 --p2 0.01 --kb 1000 --r2 0.01.
            Check clumped.tsv, members.tsv, missing-index.tsv, manifest.yaml and WARNINGS.md.
            Tied index P values follow BIM order. Older versions may select a different lead.
            Optional --compare-plink retains upstream.clumped and writes differences.tsv.
            No eligible index means no clump report. Check panel and threshold before retrying.
            SKIP3. Restore prerequisites. FAIL2. Check the inputs and retry with a new directory.
            """;

    record Options(String snpField, String pField, double p1, double p2, double r2,
                   int radius, boolean overlap, boolean indexFirst) {
        static Options parse(Map<String,String> opts) throws IOException {
            String id = opts.getOrDefault("snp-field", "SNP");
            String p = opts.getOrDefault("p-field", "P");
            if (id.isBlank() || p.isBlank() || id.equals(p)) throw new IOException("Use distinct SNP and P fields");
            double p1 = PlinkClumpTable.parseProbability(opts.getOrDefault("p1", "0.0001"), "--p1");
            double p2 = PlinkClumpTable.parseProbability(opts.getOrDefault("p2", "0.01"), "--p2");
            if (p1 == 0 || (opts.containsKey("p2") && p2 < p1))
                throw new IOException("Require 0 < p1 <= 1 and explicit p2 >= p1");
            double r2 = FollowupSupport.number(opts, "r2", .5);
            double kb = FollowupSupport.number(opts, "kb", 250);
            if (!(kb >= .001 && kb < Double.POSITIVE_INFINITY && Double.isFinite(r2) && r2 < 1))
                throw new IOException("Require --kb >= 0.001 and finite --r2 < 1");
            // PLINK stores an inclusive integer radius one bp below the requested window.
            int radius = (int) Math.min(2147483646, kb * 1000 * (1 + 0x1.0p-44) - 1);
            return new Options(id, p, p1, p2, r2, radius,
                    FollowupSupport.bool(opts, "allow-overlap", false), FollowupSupport.bool(opts, "index-first", false));
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("leads")) return PlinkLeads.run(args, out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.print(HELP);
            out.print(GleanrPriority.HELP);
            out.print(PlinkLeads.HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("bfile", "ld-panels", "input", "out", "snp-field", "p-field",
                    "p1", "p2", "r2", "kb", "allow-overlap", "index-first", "extract", "keep", "compare-plink", "timeout-seconds",
                    "gleanr-studies", "variant-qc", "hapmap3", "reference-ids"));
            boolean gleanr=opts.containsKey("gleanr-studies");
            if (!gleanr && opts.keySet().stream().anyMatch(Set.of("variant-qc","hapmap3","reference-ids")::contains))
                throw new IllegalArgumentException("Study reference options require --gleanr-studies");
            // A list may contain several Windows drive letters. Pin its files individually
            // instead of passing the list to the shared single-file input hasher.
            var transaction = new LinkedHashMap<>(opts);
            transaction.remove("input");
            return VariantScoreAnalysis.execute("plink-clump", gleanr ? "gleanr" : "report", transaction, out, err,
                    (dir, manifest, warnings) -> {
                        manifest.put("options", opts);
                        if (gleanr) GleanrPriority.run(opts,dir,manifest,warnings);
                        else execute(opts, dir, manifest, warnings, null);
                    });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See plink-clump --help.");
            return 2;
        }
    }

    static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings, Path prepared) throws Exception {
        Options o = Options.parse(opts);
        if (opts.containsKey("timeout-seconds") && !opts.containsKey("compare-plink"))
            throw new IOException("--timeout-seconds requires --compare-plink");
        var pins = new LinkedHashMap<String,Pin>();
        var sources = PlinkLdPanels.sources(opts,pins);
        Path prefix = sources.isEmpty() ? Path.of(FollowupSupport.required(opts,"bfile")) : null;
        if (prefix != null) {
            for (String ext : List.of("bed", "bim", "fam")) pins.put(ext, Pin.read(Path.of(prefix + "." + ext)));
        }
        var files = new ArrayList<Path>();
        if (prepared!=null) {
            Pin pin=Pin.read(prepared);
            files.add(pin.path());
            pins.put("report_1",pin);
        } else for (String name : FollowupSupport.required(opts, "input").split(",", -1)) {
            if (name.isBlank()) throw new IOException("Empty report name in --input");
            Pin pin = Pin.read(Path.of(name));
            files.add(pin.path());
            pins.put("report_" + files.size(), pin);
        }
        for (String key : List.of("keep", "extract", "compare-plink"))
            if (opts.containsKey(key)) pins.put(key, AnalysisFileSupport.input(opts, key));
        var hashes = new LinkedHashMap<String,String>();
        pins.forEach((name, pin) -> hashes.put(name, pin.sha256()));
        manifest.put("input_sha256", hashes);
        manifest.put("p1", o.p1());
        manifest.put("p2", o.p2());
        manifest.put("r2", o.r2());
        manifest.put("bp_radius_inclusive", o.radius());
        manifest.put("allow_overlap", o.overlap());
        manifest.put("index_first", o.indexFirst());
        manifest.put("snp_field", o.snpField());
        manifest.put("p_field", o.pField());
        if (o.r2() < 0) warnings.add("WARNING. Negative --r2 admits every defined LD value. Confirm this is intentional.");
        Set<String> extract = selection(pins.get("extract"), false);
        try (var bed = prefix == null ? null : PlinkBedDataset.open(prefix, Set.of())) {
            int[] founders = null;
            if (bed != null) {
                founders = founders(bed, selection(pins.get("keep"), true), warnings);
                manifest.put("panel_samples", bed.samples().size());
                manifest.put("panel_variants", bed.variantCount());
                manifest.put("selected_founders", founders.length);
            }
            Path bim = sources.isEmpty() ? pins.get("bim").path() : sources.get(0).bim().path();
            var tab = PlinkClumpTable.read(bed, bim, files, extract, o);
            manifest.put("association_rows", tab.records);
            manifest.put("missing_p_rows", tab.unavailable);
            manifest.put("unmatched_rows", tab.unmatched);
            manifest.put("matched_rows", tab.matched);
            manifest.put("repeated_rows", tab.repeats);
            manifest.put("matched_markers", tab.markers.size());
            manifest.put("eligible_indices", tab.eligible);
            manifest.put("absent_index_ids", tab.missing.size());
            if (tab.unavailable != 0) warnings.add("WARNING. Omitted " + tab.unavailable
                    + " rows with missing P values. Review the source tests.");
            if (tab.repeats != 0) warnings.add("WARNING. " + tab.repeats
                    + " additional matched rows counted separately. Check repeated IDs, models and report order.");
            if (tab.unmatched != 0) warnings.add("WARNING. " + tab.unmatched
                    + " association rows outside the selected panel. Check ID format, assembly and --extract. Review "
                    + tab.missing.size() + " potential index IDs in missing-index.tsv.");
            try (var missing = VariantScoreAnalysis.output(dir, "missing-index.tsv", "SNP", "P")) {
                var keys = new ArrayList<>(tab.missing.entrySet());
                keys.sort(Map.Entry.comparingByValue());
                for (var entry : keys) missing.printRecord(entry.getKey(), entry.getValue());
            }
            if (tab.eligible == 0) {
                warnings.add("WARNING. No eligible index variants. No clump report written. Check P values, --p1, panel IDs and selection.");
                manifest.put("clumps", 0);
                manifest.put("report_state", "NO_ELIGIBLE_INDEX");
            } else {
                try (var panels = PlinkLdPanels.open(sources, sources.isEmpty() ? List.of() :
                        tab.markers.stream().map(m -> new PlinkLdPanels.Locus(m.id,m.chr,m.bp)).toList(),
                        o.radius(),dir,manifest,warnings)) {
                    new PlinkClumpReport(bed, founders, panels, o).write(tab, dir, manifest, warnings);
                }
                manifest.put("report_state", "WRITTEN");
            }
        }
        if (pins.containsKey("compare-plink"))
            PlinkClumpComparison.run(dir, opts, pins, files, o, manifest, warnings);
        for (Pin pin : pins.values()) pin.check();
    }

    static Set<String> selection(Pin file, boolean pairs) throws IOException {
        if (file == null) return null;
        var keys = new HashSet<String>();
        try (var in = FollowupSupport.textReader(file.path())) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields.length != (pairs ? 2 : 1) || !keys.add(String.join("\t", fields)))
                    throw new IOException("Supply unique headerless " + (pairs ? "FID IID pairs" : "marker IDs") + " in " + file.path());
            }
        }
        if (keys.isEmpty()) throw new IOException("Empty selection in " + file.path());
        return keys;
    }

    static int[] founders(PlinkBedDataset bed, Set<String> keep, List<String> warnings) throws IOException {
        var samples = bed.samples();
        int[] selected = new int[samples.size()];
        int size = 0;
        for (int i = 0; i < samples.size(); i++) {
            var s = samples.get(i);
            if (keep != null && !keep.remove(s.familyId() + "\t" + s.individualId())) continue;
            if (s.founder()) selected[size++] = i;
        }
        if (keep != null && !keep.isEmpty()) warnings.add("WARNING. " + keep.size()
                + " --keep pairs absent from FAM. Verify sample IDs.");
        if (size == 0) throw new VariantScoreAnalysis.Unavailable("No selected founders. Check --keep and FAM parental IDs");
        return Arrays.copyOf(selected, size);
    }
}
