/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.required;

/** Native PLINK 2 hard-call pruning alongside the installed PLINK adapters. */
final class NativePruneCli {
    private NativePruneCli() {}

    static final String HELP = PlinkXPruning.HELP + """
        plink-tools --task prune --engine native --bfile PREFIX --out NEW
          --window-unit kb|variants --window-size N --r2 FRACTION
          [--step-size 1] [--pair-order backward|legacy] [--keep FID_IID] [--extract IDS]
          [--maf FRACTION | --maf-gt FRACTION]
          Apply --maf (inclusive PLINK) or --maf-gt (strict decimal) before windowing.
          Inspect maf.tsv for frequency exclusions. See docs/literature/plink-maf-prune.md.
          PLINK 2 autosomal biallelic hard calls in BIM order. Requires at least 50 founders.
          Use one FID IID pair or one variant ID per line without headers. A kb window
          requires step 1. A count window advances by the specified number of variants.
          Backward is the current default. Select legacy explicitly for older traversal.
          Results: prune.in, prune.out, decisions.tsv. Check WARNINGS.md before reusing IDs.
          Missing files skip with exit 3. For exit 2 fix inputs and use a fresh directory.
          See docs/literature/plink-native-pruning.md for the P244 command and limits.
        """;

    private static final Set<String> OPTIONS = Set.of("task","engine","bfile","out","options-file",
            "keep","extract","window-unit","window-size","step-size","r2","pair-order","maf","maf-gt");

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","prune",opts,out,err,(dir,manifest,warnings) -> {
            if (opts.containsKey("chromosome-scope")) {
                PlinkXPruning.run(parsed,dir,manifest,warnings);
                return;
            }
            PlinkToolsCli.validateOptions(opts,OPTIONS);
            var config = settings(opts);
            var filter = PruneMaf.parse(opts);
            manifest.put("engine","native-plink2-hardcall-pruning");
            if (parsed.recipeSha256()!=null) manifest.put("options_file_sha256",parsed.recipeSha256());
            manifest.put("window_unit",config.kb() ? "kb" : "variants");
            manifest.put("window_size",config.size());
            manifest.put("step_size",config.step());
            manifest.put("r2",config.r2());
            manifest.put("pair_order",config.backward() ? "backward" : "legacy");
            warnings.add("Windowed pruning does not establish genome-wide independence. Confirm the founder "
                    + "panel, ancestry and build. Use prune.in for a separate extraction. Genotypes are unchanged.");
            if (!opts.containsKey("pair-order"))
                warnings.add("Using backward order (PLINK 2 mode 2). For a study without a recorded version, "
                        + "also check --pair-order legacy in a separate directory.");
            try (var input = PlinkLdInputs.open(opts,manifest,warnings)) {
                if (input.founders()<50)
                    throw new IOException("PLINK 2 pruning needs at least 50 selected founders. Check FAM and --keep");
                var selected = filter == null ? input.markers() : filter.select(input,dir,manifest,warnings);
                new NativePruning(input,config,selected).write(dir,manifest,warnings);
                input.check();
            }
        });
    }

    private static NativePruning.Config settings(Map<String,String> opts) {
        String unit = required(opts,"window-unit");
        int size = Integer.parseInt(required(opts,"window-size"));
        int step = Integer.parseInt(opts.getOrDefault("step-size","1"));
        double r2 = Double.parseDouble(required(opts,"r2"));
        String order = opts.getOrDefault("pair-order","backward");
        boolean kb = unit.equals("kb");
        if (!kb && !unit.equals("variants"))
            throw new IllegalArgumentException("Use --window-unit kb or variants");
        if (!Set.of("backward","legacy").contains(order))
            throw new IllegalArgumentException("Use --pair-order backward or legacy");
        if (size<(kb ? 1 : 2) || (kb && size>Integer.MAX_VALUE/1000))
            throw new IllegalArgumentException("Require a positive kb window in range or at least two variants");
        if (step<1 || step>size || (kb && step!=1))
            throw new IllegalArgumentException("Use --step-size 1 for kb or a variant count from 1 through window size");
        if (!(r2>0 && r2<1))
            throw new IllegalArgumentException("Use a finite --r2 strictly between 0 and 1");
        return new NativePruning.Config(kb,size,step,r2,order.equals("backward"));
    }
}
