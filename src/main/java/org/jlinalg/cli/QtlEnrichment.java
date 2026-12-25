/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.ColocGroupGraph.Node;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Lawrence et al. (P234), Figure S12B. Each SuSiE set contributes one observation. */
final class QtlEnrichment {
    static final String HELP = """
        vep-tools qtl-enrichment --mode audit|fit --susie SETS --pairs PAIRS [--tissue NAME]
          [--annotations PANEL.tsv] --out NEW
          Supply the P234 susie and pair_colocalizations tar.gz archives, or two single-tissue
          TSV files (plain or .gz) with --tissue. Audit verifies sets, PIP mass and QTL groups.
          Fit also requires a long gene-by-variant panel of VEP INFO, TAD flags and signed log2 aFC.
          This command consumes existing annotations. It does not run VEP, SuSiE or aFC.
          Inspect WARNINGS.md and every enrichment.tsv reason. SKIP3 means restore missing inputs.
          For FAIL2 correct the cited input and retry with new output. See docs/literature/qtl-enrichment.md.
        """;

    record Key(String tissue, String id) {}

    static final class Credible {
        final String cluster;
        final String[] genes;
        final Map<String,Double> variants = new LinkedHashMap<>();
        double mass;
        String signal;

        Credible(String cluster) throws IOException {
            this.cluster = cluster;
            genes = cluster.split("_",-1);
            var seen = new HashSet<String>();
            for (String gene : genes) {
                String bare = gene.split("\\.",2)[0];
                if (bare.isBlank() || !seen.add(bare)) throw new IOException("Invalid cluster genes in " + cluster);
            }
            if (genes.length < 2) throw new IOException("Expected two or more genes in " + cluster);
        }
    }

    private final Map<Key,Credible> sets = new LinkedHashMap<>();
    private final String selected;

    private QtlEnrichment(String selected) { this.selected = selected; }

    private void add(String tissue, Node node, String variant, double pip) throws IOException {
        if (selected != null && !tissue.equals(selected)) return;
        Key key = new Key(tissue,node.id());
        Credible set = sets.get(key);
        if (set == null) sets.put(key,set = new Credible(node.cluster()));
        if (set.variants.putIfAbsent(variant,pip) != null)
            throw new IOException("Duplicate variant " + variant + " in " + key);
        set.mass += pip;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("-h","--help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var flags = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(flags,Set.of("mode","susie","pairs","tissue","annotations","out"));
            var job = new QtlEnrichment(opts.get("tissue"));
            return VariantScoreAnalysis.execute("vep-tools","qtl-enrichment",opts,out,err,
                    (dir,manifest,warnings) -> job.process(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See vep-tools qtl-enrichment --help.");
            return 2;
        }
    }

    private void process(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                         List<String> warnings) throws IOException {
        String mode = FollowupSupport.required(opts,"mode");
        boolean fit = mode.equals("fit");
        if (!fit && !mode.equals("audit")) throw new IOException("Use --mode audit or fit");
        if (fit && !opts.containsKey("annotations"))
            throw new VariantScoreAnalysis.Unavailable("Supply --annotations for fit or use --mode audit");
        if (!fit && opts.containsKey("annotations")) throw new IOException("Use --mode fit with --annotations");
        var setsPin = PhmTables.input(opts,"susie");
        var pairsPin = PhmTables.input(opts,"pairs");
        var panel = fit ? PhmTables.input(opts,"annotations") : null;
        boolean archive = setsPin.path().toString().endsWith(".tar.gz");
        if (archive != pairsPin.path().toString().endsWith(".tar.gz") || (!archive && selected == null))
            throw new IOException("Supply two matching .tar.gz archives or two TSVs with --tissue");
        manifest.put("mode",mode);
        manifest.put("edge_rule","QTL pairs only, PP.H4 > 0.75");
        if (selected != null) manifest.put("selected_tissue",selected);
        var components = ColocGroups.qtlOnly(setsPin.path(),pairsPin.path(),archive ? null : selected,
                this::add,manifest,warnings);
        if (sets.isEmpty()) throw new IOException("No credible sets for the selected tissues. Check --tissue");
        int signals = 0;
        for (var entry : components.entrySet()) {
            String tissue = entry.getKey();
            if (selected != null && !tissue.equals(selected)) continue;
            for (var group : entry.getValue()) {
                String signal = String.join("-",group.stream().map(Node::id).toList());
                for (Node n : group) sets.get(new Key(tissue,n.id())).signal = signal;
                signals++;
            }
        }
        manifest.put("qtl_signals",signals);
        manifest.put("credible_sets",sets.size());
        writeSets(dir,warnings);
        if (panel != null) {
            new QtlAnnotations(sets).process(panel.path(),dir,manifest,warnings);
            panel.check();
            manifest.put("annotations_sha256",panel.sha256());
        } else warnings.add("AUDIT ONLY. No enrichment was estimated. Supply --annotations with --mode fit.");
        setsPin.check();
        pairsPin.check();
        manifest.put("susie_sha256",setsPin.sha256());
        manifest.put("pairs_sha256",pairsPin.sha256());
    }

    private void writeSets(Path dir, List<String> warnings) throws IOException {
        int excess = 0;
        try (var writer = output(dir,"credible-sets.tsv","tissue","signal_id","cs_phenotype_id",
                "cluster_id","variants","pip_sum")) {
            for (var entry : sets.entrySet()) {
                Key key = entry.getKey();
                Credible cs = entry.getValue();
                if (cs.signal == null || !(cs.mass > 0)) throw new IOException("Missing group or zero PIP mass for " + key);
                if (cs.mass > 1 + 1e-12) excess++;
                writer.printRecord(key.tissue,cs.signal,key.id,cs.cluster,cs.variants.size(),cs.mass);
            }
        }
        if (excess > 0) warnings.add(excess + " credible sets have PIP mass above one. Check credible-sets.tsv. "
                + "The weighted mean uses each observed sum without clipping.");
    }
}
