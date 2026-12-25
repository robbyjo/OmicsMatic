/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.math.BigDecimal;
import java.util.Collections;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.integer;

final class PlinkLdCli {
    private PlinkLdCli() {}

    static final String HELP = """
        plink-tools --task ld --bfile PREFIX --out NEW [--keep FID_IID] [--extract IDS]
          Native Java autosomal hard-call LD for founders. Input is BED/BIM/FAM in variant order.
          [--stat r2|r] [--allele-order bim|minor] [--format table|square|decay|regions]
          Square: [--encoding text|bin] all selected markers, including cross-chromosome pairs.
          Table: [--ld-window 10] [--ld-window-kb 1000] [--ld-window-r2 0.2] [--r2-rule ge|gt]
                 [--ld-snp ID | --ld-snp-list IDS | --pairs TSV]
          Decay: --ld-window-kb KB --bin-bp BP [--bin-rule right|left] [--zero-distance exclude|include]
                 [--ld-window N] Optional exclusive rank bound. Default includes all ranks and all defined r2.
                 For independent populations replace --bfile/--keep/--extract with --decay-panels TSV
                 (panel bfile keep extract). See docs/literature/plink-ld-decay.md.
                 Outputs decay.tsv, panels.tsv and, for supported dimensions, decay.svg.
          Regions: --regions TSV (region chr start end, 1-based inclusive) --maf-gt FRACTION
                   [--ld-panels TSV (panel bfile keep extract) instead of --bfile/--keep/--extract]
                   [--stat r|r2] [--encoding text|bin] [--allele-order bim|minor|first]
                   See regions.tsv, filters.tsv and docs/literature/plink-ld-regions.md.
          Supply one ID per line or explicit SNP_A and SNP_B tab-separated columns with header.
          Explicit pairs bypass default distance and rank limits. Supplied limits still apply.
          Named leads include self and both directions when eligible. Filters always operate on r2.
          Table or square: markers.tsv, plink.ld or plink.ld.bin, and paired-n.tsv or pair-audit.tsv.
          NaN marks undefined estimates. Review WARNINGS.md and docs/literature/plink-ld.md.
          Missing input skips with exit 3. Correct invalid inputs after exit 2. Use a fresh output path.
        """;

    static final Set<String> ALLOWED = Set.of("task","bfile","keep","extract","format","stat","encoding",
            "allele-order","ld-window","ld-window-kb","ld-window-r2","r2-rule","ld-snp","ld-snp-list",
            "regions","ld-panels","maf-gt","pairs","out","options-file","bin-bp","bin-rule","zero-distance","decay-panels");
    private static final Set<String> TABLE = Set.of("ld-window","ld-window-kb","ld-window-r2",
            "r2-rule","ld-snp","ld-snp-list","pairs");

    record Config(boolean square, boolean binary, boolean signed, boolean minor,
                  int window, int maxBp, BigDecimal cutoff, boolean strict) {}

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var o = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","ld",o,out,err,(dir,manifest,warnings) -> {
            PlinkToolsCli.validateOptions(o,ALLOWED);
            manifest.put("engine","native-java-hardcall-ld");
            if (parsed.recipeSha256() != null) manifest.put("options_file_sha256",parsed.recipeSha256());
            if ("regions".equals(o.get("format"))) {
                PlinkLdRegions.run(dir, o, manifest, warnings);
                return;
            }
            if (!Collections.disjoint(Set.of("regions","ld-panels","maf-gt"),o.keySet()))
                throw new IllegalArgumentException("Use --format regions for --regions, --maf-gt and --ld-panels");
            if ("decay".equals(o.get("format"))) {
                PlinkLdDecay.run(dir, o, manifest, warnings);
                return;
            }
            if (!Collections.disjoint(Set.of("bin-bp","bin-rule","zero-distance","decay-panels"),o.keySet()))
                throw new IllegalArgumentException("Distance bins and panel lists require --format decay");
            Config c = config(o);
            manifest.put("statistic",c.signed ? "r" : "r2");
            manifest.put("counted_allele",c.minor ? "founder minor, BIM A1 on ties" : "BIM A1");
            manifest.put("format",c.square ? "square" : "table");
            manifest.put("encoding",c.binary ? "float64 little endian" : "text");
            if (!c.square) {
                manifest.put("rank_gap_exclusive",c.window);
                manifest.put("bp_gap_inclusive",c.maxBp);
                manifest.put("r2_rule",c.strict ? "gt" : "ge");
                manifest.put("r2_cutoff",c.cutoff.toString());
            }
            try (var inputs = PlinkLdInputs.open(o,manifest,warnings)) {
                new PlinkLdReport(dir,inputs,c).write(o,manifest,warnings);
                inputs.check();
            }
        });
    }

    private static Config config(Map<String,String> o) {
        boolean square = option(o,"format","table","square");
        boolean binary = option(o,"encoding","text","bin");
        boolean signed = option(o,"stat","r2","r");
        boolean minor = option(o,"allele-order","bim","minor");
        boolean strict = option(o,"r2-rule","ge","gt");
        if (square && !Collections.disjoint(TABLE,o.keySet()))
            throw new IllegalArgumentException("Square matrices include every pair. Remove table filters or use --format table");
        if (binary && !square) throw new IllegalArgumentException("--encoding bin requires --format square");
        if (Set.of("ld-snp","ld-snp-list","pairs").stream().filter(o::containsKey).count() > 1)
            throw new IllegalArgumentException("Choose only one of --ld-snp, --ld-snp-list and --pairs");
        boolean explicit = o.containsKey("pairs");
        int window = integer(o,"ld-window",explicit ? Integer.MAX_VALUE : 10,2,Integer.MAX_VALUE);
        BigDecimal kb = decimal(o,"ld-window-kb","1000");
        if (kb.signum() < 0) throw new IllegalArgumentException("--ld-window-kb must be nonnegative");
        int bp = explicit && !o.containsKey("ld-window-kb") ? Integer.MAX_VALUE
                : kb.movePointRight(3).min(BigDecimal.valueOf(Integer.MAX_VALUE)).intValue();
        BigDecimal cutoff = decimal(o,"ld-window-r2","0.2");
        if (cutoff.signum() < 0 || cutoff.compareTo(BigDecimal.ONE) > 0)
            throw new IllegalArgumentException("--ld-window-r2 must lie in [0,1]");
        return new Config(square,binary,signed,minor,window,bp,cutoff,strict);
    }

    static BigDecimal decimal(Map<String,String> o,String name,String fallback) {
        try {
            var value = new BigDecimal(o.getOrDefault(name,fallback));
            if (value.scale() < -308 || value.scale() > 324 || value.precision() > 324)
                throw new NumberFormatException();
            return value;
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Supply a finite numeric --" + name,e);
        }
    }

    private static boolean option(Map<String,String> o,String key,String first,String second) {
        String value = o.getOrDefault(key,first);
        if (value.equals(first)) return false;
        if (value.equals(second)) return true;
        throw new IllegalArgumentException("--" + key + " requires " + first + " or " + second);
    }
}
