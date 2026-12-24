/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkSexCheck.Regions;
import org.jlinalg.cli.PlinkLdInputs.Marker;

/** R051 pruning on prepared hard calls. The assembly and PAR grouping are explicit. */
record PlinkXPruning(Regions build, boolean joined) {
    static final String HELP = """
        plink-tools --task prune --engine native --chromosome-scope r051|r051-joined-par
          --genome-build GRCh37|GRCh38 --bfile PREFIX --out NEW [--keep FID_IID] [--extract IDS]
          R051 uses PLINK 1.9 count windows of 50, step 5 and r2 > 0.1 in forward order.
          Use a prefiltered panel. Known-sex founders for autosomes and PAR, female founders
          alone for non-PAR X. Supply X/23 or an assembly-consistent split X/23 and XY/25.
          r051 keeps PAR1 and PAR2 separate. r051-joined-par tests them as one XY chromosome.
          Inspect founder counts and regions in decisions.tsv. See docs/literature/plink-x-pruning.md.
        """;

    private static final Set<String> OPTIONS = Set.of("task","engine","bfile","out","options-file",
            "keep","extract","genome-build","chromosome-scope","window-unit","window-size",
            "step-size","r2","pair-order");
    enum Region { AUTOSOME, PAR1, X_NONPAR, PAR2 }

    static void run(PlinkToolsCli.Parsed parsed, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var opts = parsed.options();
        PlinkToolsCli.validateOptions(opts, OPTIONS);
        Regions assembly = switch (FollowupSupport.required(opts,"genome-build")) {
            case "GRCh37" -> Regions.GRCh37;
            case "GRCh38" -> Regions.GRCh38;
            default -> throw new IOException("Confirm --genome-build GRCh37 or GRCh38 for X pruning");
        };
        boolean join = switch (opts.get("chromosome-scope")) {
            case "r051" -> false;
            case "r051-joined-par" -> true;
            default -> throw new IOException("Use r051 or r051-joined-par for native sex-aware pruning");
        };
        if (!opts.getOrDefault("window-unit","variants").equals("variants")
                || !opts.getOrDefault("pair-order","legacy").equals("legacy")
                || !opts.getOrDefault("window-size","50").equals("50")
                || !opts.getOrDefault("step-size","5").equals("5")
                || Double.parseDouble(opts.getOrDefault("r2","0.1")) != 0.1)
            throw new IOException("R051 requires --indep-pairwise 50 5 0.1 and legacy traversal");
        manifest.put("engine","native-plink1-r051");
        manifest.put("genome_build",assembly.name());
        manifest.put("par_windows",join ? "joined" : "separate");
        manifest.put("window_unit","variants");
        manifest.put("window_size",50);
        manifest.put("step_size",5);
        manifest.put("r2",0.1);
        manifest.put("pair_order","legacy");
        if (parsed.recipeSha256()!=null) manifest.put("options_file_sha256",parsed.recipeSha256());
        warnings.add("R051 requires a prefiltered panel. Verify ancestry, relatedness, withdrawals, MHC "
                + "exclusion, MAF, missingness and HWE before using prune.in. No QC thresholds were applied here.");
        warnings.add("Check the assembly and FAM sex codes. Only female founders contribute to non-PAR X. "
                + "PAR1 and PAR2 use " + (join ? "one combined window series." : "separate window series.")
                + " The paper does not specify whether the PAR ends were combined.");
        var profile = new PlinkXPruning(assembly,join);
        try (var input = PlinkLdInputs.open(opts,manifest,warnings,true)) {
            var order = profile.layout(input.markers(),manifest);
            if (order.nonParCount > 0 && input.females() < 2)
                throw new IOException("Select at least two female founders for non-PAR X. Check FAM sex and --keep");
            if (order.nonParCount < input.markers().size()
                    && (input.females() == 0 || input.females() == input.founders()))
                warnings.add("Only one recorded sex is represented among selected founders for autosomes or PAR.");
            var config = new NativePruning.Config(false,50,5,0.1,false);
            new NativePruning(input,config,order.markers,order).write(dir,manifest,warnings);
            input.check();
        }
    }

    /** Grouped window order and its inverse retain the original selected BIM order on export. */
    record Layout(List<Marker> markers, int[] bimOrder, Region[] regions, boolean joined, int nonParCount) {
        boolean sameBlock(int first, int second) {
            if (regions[first] == Region.AUTOSOME || regions[second] == Region.AUTOSOME)
                return markers.get(first).chr() == markers.get(second).chr();
            return regions[first] == regions[second]
                    || (joined && regions[first] != Region.X_NONPAR && regions[second] != Region.X_NONPAR);
        }
    }

    Region region(Marker m) throws IOException {
        if (m.bp() <= 0) throw new IOException("Require positive positions. Check " + m.id());
        if (m.chr() <= 22) return Region.AUTOSOME;
        if (m.bp() > (build == Regions.GRCh37 ? 155270560 : 156040895))
            throw new IOException("X coordinate outside " + build + " at " + m.id());
        int par = build.pseudoautosomalRegion(m.bp());
        if (m.chr() == 25 && par == 0)
            throw new IOException("XY marker outside PAR. Check build and split-X labels at " + m.id());
        return par == 1 ? Region.PAR1 : par == 2 ? Region.PAR2 : Region.X_NONPAR;
    }

    private Layout layout(List<Marker> original, Map<String,Object> manifest) throws IOException {
        int n = original.size();
        boolean split = false, unsplit = false;
        int[] counts = new int[Region.values().length];
        for (var m : original) {
            var region = region(m);
            counts[region.ordinal()]++;
            if (m.chr() == 25) split = true;
            if (m.chr() == 23 && region != Region.X_NONPAR) unsplit = true;
        }
        if (split && unsplit)
            throw new IOException("PAR calls have both X and XY labels. Use one consistent split convention");
        int[] offset = new int[counts.length];
        int start = 0;
        for (Region r : List.of(Region.AUTOSOME,Region.X_NONPAR,Region.PAR1,Region.PAR2)) {
            manifest.put("markers_" + r.name().toLowerCase(Locale.ROOT),counts[r.ordinal()]);
            offset[r.ordinal()] = start;
            start += counts[r.ordinal()];
        }
        // Stable partition puts the PARs next to one another without sorting within a region.
        var markers = new Marker[n];
        var regions = new Region[n];
        var bimOrder = new int[n];
        for (int i=0;i<n;i++) {
            Marker m = original.get(i);
            Region r = region(m);
            int pos = offset[r.ordinal()]++;
            bimOrder[i] = pos;
            markers[pos] = m;
            regions[pos] = r;
        }
        return new Layout(Arrays.asList(markers),bimOrder,regions,joined,counts[Region.X_NONPAR.ordinal()]);
    }
}
