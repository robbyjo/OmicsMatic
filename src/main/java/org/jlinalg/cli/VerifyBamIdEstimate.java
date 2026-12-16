/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class VerifyBamIdEstimate {
    private VerifyBamIdEstimate() {}
    private static final String HEADER = "#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\tFREELK1\tFREELK0\tFREE_RH\tFREE_RA\tCHIPMIX\tCHIPLK1\tCHIPLK0\tCHIP_RH\tCHIP_RA\tDPREF\tRDPHET\tRDPALT";
    private static final Set<String> KEYS = Set.of("bam","vcf","bai","runtime-version","out","mode","sample-id","min-mapq","min-baseq","max-baseq",
            "max-depth","min-af","min-maf","min-call-rate","precise","ignore-rg","count-overlaps");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println("verifybamid estimate --bam SORTED.bam --vcf SNPS.vcf[.gz] --out NEW [--runtime-version 1.1.3|1.1.1]");
            out.println("--mode site|self|best (default site), --sample-id NAME, --ignore-rg true. Outputs selfSM.tsv and depthSM.tsv; best mode also writes bestSM.tsv.");
            out.println("Use biallelic SNPs and matching assembly. site requires INFO/AF or AC and AN; self/best use diploid GT for genotype comparison.");
            out.println("--min-mapq 10 --min-baseq 13 --max-baseq 40 --max-depth 20 --min-af 0.01 --min-call-rate 0.5 --precise false --count-overlaps false");
            return 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), KEYS);
            return VariantScoreAnalysis.execute("VerifyBamID", "estimate", opts, out, err,
                    (work, manifest, warnings) -> estimate(opts, work, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See verifybamid estimate --help.");
            return 2;
        }
    }

    private static void estimate(Map<String,String> opts, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String version = opts.getOrDefault("runtime-version","1.1.3");
        String mode = opts.getOrDefault("mode","site");
        if (!Set.of("1.1.1","1.1.3").contains(version)) throw new IOException("Choose --runtime-version 1.1.1 or 1.1.3");
        if (!Set.of("site","self","best").contains(mode)) throw new IOException("Choose --mode site, self or best");
        if (!FollowupSupport.bool(opts,"ignore-rg",true)) throw new IOException("Use estimate-original for separate read-group fits, or --ignore-rg true for one sample");
        if (opts.containsKey("min-maf") && opts.containsKey("min-af")) throw new IOException("Use just one of --min-af and --min-maf");
        double minAf = FollowupSupport.number(opts,opts.containsKey("min-maf")?"min-maf":"min-af",0.01);
        double callRate = FollowupSupport.number(opts,"min-call-rate",0.5);
        if (minAf < 0 || minAf > 1 || callRate < 0 || callRate > 1) throw new IOException("Require frequencies and call rates in [0,1]");
        var config = new VerifyBamIdSites.Options(version.equals("1.1.1"), mode,
                FollowupSupport.integer(opts,"min-mapq",10,0,255), FollowupSupport.integer(opts,"min-baseq",13,0,93),
                FollowupSupport.integer(opts,"max-baseq",40,0,93), FollowupSupport.integer(opts,"max-depth",20,1,1000000),
                minAf, callRate, FollowupSupport.bool(opts,"count-overlaps",false));
        boolean precise = FollowupSupport.bool(opts,"precise",false);
        Path bam = file(opts,"bam"), vcf = file(opts,"vcf");
        Path index = opts.containsKey("bai") ? file(opts,"bai") : SamFiles.findIndex(bam);
        if (index == null || !Files.isRegularFile(index)) throw new VariantScoreAnalysis.Unavailable("Missing BAM index; run samtools index on the coordinate-sorted BAM");
        if (opts.containsKey("bai") && config.legacy()) throw new IOException("Use an adjacent standard BAM index for release 1.1.1");
        manifest.put("input_file_sha256", Map.of("bam",FollowupSupport.hash(bam),"vcf",FollowupSupport.hash(vcf),"bai",FollowupSupport.hash(index)));
        manifest.put("source_version",version);
        manifest.put("mode",mode);
        String sample;
        VerifyBamIdSites.Panel panel;
        try (var bamReader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .open(SamInputResource.of(bam).index(index))) {
            if (!bamReader.hasIndex() || bamReader.getFileHeader().getSortOrder() != SAMFileHeader.SortOrder.coordinate)
                throw new IOException("Provide an indexed coordinate-sorted BAM");
            Set<String> samples = new LinkedHashSet<>();
            for (var rg : bamReader.getFileHeader().getReadGroups()) if (rg.getSample() != null) samples.add(rg.getSample());
            if (samples.size() > 1) throw new IOException("Separate BAM samples before fitting aggregate contamination");
            sample = opts.getOrDefault("sample-id", samples.isEmpty() ? "UNKNOWN_SM" : samples.iterator().next());
            if (sample.isBlank() || sample.contains("\t") || sample.contains("\n")) throw new IOException("Provide a single nonblank sample identifier");
            panel = VerifyBamIdSites.read(vcf, sample, config, warnings);
            VerifyBamIdSites.pileup(panel, bamReader, config, warnings);
        }
        long observations = panel.sites().stream().mapToLong(s -> s.depth).sum();
        if (observations == 0) throw new IOException("No usable read observations. Check assembly, chromosome names, target overlap, flags and quality thresholds");
        manifest.put("usable_read_observations",observations);
        manifest.put("eligible_snps",panel.sites().size());
        manifest.put("covered_snps",panel.sites().stream().filter(s -> s.depth > 0).count());
        var free = VerifyBamIdFit.fit(panel.sites(), -1, precise, config.legacy());
        if (!free.informative()) warnings.add("FREEMIX is NA because the sequence-only likelihood is flat. Supply covered polymorphic sites with multiple informative reads.");
        int best = -1, self = panel.candidates().indexOf(sample);
        var fits = new ArrayList<VerifyBamIdFit.Fit>();
        for (int i = 0; i < panel.candidates().size(); i++) {
            boolean measured = false;
            for (var site : panel.sites()) if (site.depth > 0 && site.genotypes[i] >= 0) { measured = true; break; }
            var fit = measured ? VerifyBamIdFit.fit(panel.sites(), i, precise, config.legacy()) : null;
            fits.add(fit);
            if (fit != null && fit.informative() && (best < 0 || fit.fraction() < fits.get(best).fraction())) best = i;
        }
        if (self >= 0 && (fits.get(self) == null || !fits.get(self).informative())) warnings.add("Self CHIPMIX is NA. Provide independent calls at covered informative SNPs.");
        if (mode.equals("best") && best < 0) warnings.add("No identifiable genotype candidate. Check array IDs, covered SNPs and allele coding.");
        table(work.resolve("selfSM.tsv"), panel, sample, observations, free, self, fits);
        if (mode.equals("best")) table(work.resolve("bestSM.tsv"), panel, sample, observations, free, best, fits);
        long[] depths = new long[config.maxDepth()+1];
        for (var site : panel.sites()) depths[site.depth]++;
        long cumulative = 0;
        try (var writer = Files.newBufferedWriter(work.resolve("depthSM.tsv"))) {
            writer.write("#RG\tDEPTH\t#SNPs\t%SNPs\t%CUMUL\n");
            for (int d = depths.length - 1; d >= 0; d--) {
                cumulative += depths[d];
                writer.write(String.format(Locale.ROOT,"ALL\t%d\t%d\t%.5f\t%.5f%n",d,depths[d],
                        (double)depths[d]/panel.sites().size(),(double)cumulative/panel.sites().size()));
            }
        }
    }

    private static Path file(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,key));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " file " + path);
        return path;
    }

    private static void table(Path path, VerifyBamIdSites.Panel panel, String sample, long observations,
                              VerifyBamIdFit.Fit free, int id, List<VerifyBamIdFit.Fit> fits) throws IOException {
        var f = new ArrayList<>(List.of(sample,"ALL",id < 0 ? "NA" : panel.candidates().get(id),
                Integer.toString(panel.sites().size()),Long.toString(observations),num((double)observations/panel.sites().size(),2),
                num(free.fraction(),5),num(free.fittedNll(),2),num(free.nullNll(),2),"NA","NA"));
        var fit = id < 0 ? null : fits.get(id);
        if (fit == null || !fit.informative()) f.addAll(Collections.nCopies(8,"NA"));
        else {
            long[] sites = new long[3], reads = new long[3];
            for (var s : panel.sites()) {
                int g = s.genotypes[id];
                if (g >= 0) { sites[g]++; reads[g] += s.depth; }
            }
            double homRefDepth = (double)reads[0] / sites[0];
            f.addAll(List.of(num(fit.fraction(),5),num(fit.fittedNll(),2),num(fit.nullNll(),2),"NA","NA",
                    num(homRefDepth,3),num(reads[1] / homRefDepth / sites[1],4),num(reads[2] / homRefDepth / sites[2],4)));
        }
        Files.writeString(path, HEADER + "\n" + String.join("\t",f) + "\n");
    }

    private static String num(double n, int digits) {
        return Double.isFinite(n) ? String.format(Locale.ROOT,"%." + digits + "f",n) : "NA";
    }
}
