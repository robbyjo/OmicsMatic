/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class PopLdDecayStats {
    private PopLdDecayStats() {}
    private static final String HELP = """
            poplddecay stats --vcf INPUT.vcf[.gz] --out NEW_DIRECTORY [--edition 3.26|3.41|3.42]
              [--samples SUBPOP.txt] [--max-distance-kb N] [--maf F] [--het F] [--miss F] [--out-type N]
            The default is 3.42, 300 kb, MAF 0.005, Het 0.88, Miss 0.25. GT must be first in FORMAT.
            For 3.41/3.42 choose type 1 (r² summary, default), 2 (joint summary), 3 (r² pairs),
            4 (joint histogram), 5 (r² histogram), or 6 (joint pairs). For 3.26 choose the original
            -OutPairLD numbering: 0 (r² summary, default), 1 (r² pairs), 2 (joint summary), 3 (joint pairs).
            decay.stat.gz is directly readable by the corresponding original plotting scripts.
            Pair modes also produce decay.LD.gz. selected-samples.tsv lists the samples in VCF order.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts=options(args,Set.of("vcf","edition","samples","out","out-type","maf","het","miss","max-distance-kb"));
            return VariantScoreAnalysis.execute("PopLDdecay","stats",opts,out,err,
                    (dir,manifest,warnings)->analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See poplddecay stats --help."); return 2;
        }
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String edition=opts.getOrDefault("edition","3.42");
        if (!Set.of("3.26","3.41","3.42").contains(edition)) throw new IOException("Choose edition 3.26, 3.41 or 3.42");
        boolean legacy=edition.equals("3.26");
        int type=integer(opts,"out-type",legacy?0:1,legacy?0:1,legacy?3:6);
        int kb=integer(opts,"max-distance-kb",300,0,2147483);
        double maf=number(opts,"maf",0.005), het=number(opts,"het",0.88), miss=number(opts,"miss",0.25);
        if (maf<0 || maf>0.5 || het<0 || het>1 || miss<0 || miss>1)
            throw new IOException("Choose --maf in [0,0.5] and --het and --miss in [0,1]");
        Path vcf=Path.of(required(opts,"vcf")), roster=opts.containsKey("samples")?Path.of(required(opts,"samples")):null;
        var before=Files.readAttributes(vcf,BasicFileAttributes.class);
        var digests=new LinkedHashMap<String,String>();
        digests.put("vcf",hash(vcf));
        if (roster!=null) digests.put("samples",hash(roster));
        manifest.put("input_sha256",digests);
        manifest.put("source_edition",edition);
        manifest.put("source_method",1);
        manifest.put("out_type",type);
        manifest.put("maximum_distance_bp",1000L*kb);
        manifest.put("maf_min",maf); manifest.put("het_max",het); manifest.put("miss_max",miss);
        var pairs=new PopLdDecayPairs(type,1000L*kb,legacy);
        PopLdDecayVcf data;
        try {
            data=PopLdDecayVcf.read(vcf,roster,maf,het,miss,legacy);
            var after=Files.readAttributes(vcf,BasicFileAttributes.class);
            if (before.size()!=after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                    || !Objects.equals(before.fileKey(),after.fileKey()) || (roster!=null && !digests.get("samples").equals(hash(roster))))
                throw new IOException("VCF or sample roster changed during analysis");
            if (data.retained==0) throw new IOException("No retained VCF positions. Check GT encoding, roster, SNP types and filters");
            pairs.write(data,dir);
        } catch (OutOfMemoryError insufficientHeap) {
            throw new VariantScoreAnalysis.Unavailable("Insufficient Java heap for retained VCF sites or histogram bins. "
                    +"Increase -Xmx or run per chromosome and combine the distance sums and pair counts");
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("selected-samples.tsv"))) {
            writer.write("sample\n");
            for (String id:data.samples) { writer.write(id); writer.write('\n'); }
        }
        manifest.put("phase_rule",legacy?"preserve input allele slots for all delimiters":
                (data.phased?"first genotype phased; preserve input allele slots":"first genotype unphased; order heterozygotes major/minor"));
        manifest.put("selected_samples",data.samples.size());
        manifest.put("vcf_records",data.records); manifest.put("retained_positions",data.retained);
        manifest.put("multibase_allele_exclusions",data.multiBase); manifest.put("missing_filter_exclusions",data.missingFilter);
        manifest.put("heterozygosity_filter_exclusions",data.hetFilter); manifest.put("observed_allele_count_exclusions",data.alleleFilter);
        manifest.put("maf_exclusions",data.mafFilter); manifest.put("later_duplicate_positions",data.duplicates);
        manifest.put("mixed_phase_delimiters",data.mixedPhase); manifest.put("partial_gt",data.partial);
        manifest.put("within_distance_pairs",pairs.compared); manifest.put("source_accepted_pairs",pairs.accepted);
        manifest.put("histogram_max_distance_omissions",pairs.histogramBoundary);
        if (data.mixedPhase>0 && !legacy) warnings.add("Mixed GT delimiters. The first sample of the first VCF data row determines phase mode for the entire file. Check the phase convention before interpreting LD.");
        if (data.partial>0) warnings.add("Found "+data.partial+" partial GT calls. The source treats a leading missing allele as a fully missing genotype and a trailing missing allele as an observed allele symbol. Review these calls before interpretation.");
        if (pairs.accepted==0) warnings.add("No eligible same-chromosome pairs. Check retained positions, the selected population and --max-distance-kb.");
    }
}
