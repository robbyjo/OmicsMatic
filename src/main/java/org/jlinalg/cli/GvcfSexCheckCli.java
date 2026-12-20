/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Study R047, Supplementary Note 3. Independent implementation of the published ratio. */
public final class GvcfSexCheckCli {
    private GvcfSexCheckCli() {}
    private static final String HELP = """
            gvcf-sexcheck --input calls.vcf.gz --panel chrX.tsv --out NEW
                [--min-sites 1] [--min-call-rate 1]
            Use one diploid sample after GenotypeGVCFs. Supply calls including homozygous reference
            genotypes. Raw gVCF reference blocks are unsupported. Match the panel build and strand.
            Panel header (tabs): CHROM POS REF ALT AF_NFE. Use chrX or X SNPs, alternate frequencies
            from gnomAD Non-Finnish Europeans and a documented mask. Only MAF > 0.2 is eligible.
            Compare observed heterozygotes with sum(2p(1-p)) at usable sites. Ratios below 0.3
            yield MALE, above 0.7 FEMALE, and otherwise UNDETERMINED, including both boundaries.
            Default requires complete calls. Set minimums explicitly for your validated QC policy.
            This implements the published R047 rule. The original script and marker panel are
            not included. Check WARNINGS.md and analysis-status.json before using summary.tsv.
            NO_RESULT: inspect panel coverage and diploid calls. SKIP3: supply readable files.
            FAIL2: fix options or data and retry with a new directory. Keep sample outputs private.
            """;

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=options(args,Set.of("input","panel","min-sites","min-call-rate","out"));
            List<String> warnings=new ArrayList<>();
            int[] code={0};
            transaction(opts,"gvcf-sexcheck",(dir,manifest)-> {
                manifest.put("study","R047");
                manifest.put("method","Independent diploid chromosome X heterozygosity check");
                String status;
                try {
                    int min=integer(opts,"min-sites",1,1,Integer.MAX_VALUE);
                    String value=opts.getOrDefault("min-call-rate","1");
                    if (!value.matches("(?:[01](?:\\.[0-9]{1,32})?|\\.[0-9]{1,32})")
                            || new BigDecimal(value).compareTo(BigDecimal.ONE)>0)
                        throw new IOException("Set --min-call-rate to a decimal from 0 through 1");
                    BigDecimal rate=new BigDecimal(value);
                    manifest.put("min_sites",min);
                    manifest.put("min_call_rate",value);
                    Path panel=file(opts,"panel"), calls=file(opts,"input");
                    String before=hash(panel);
                    manifest.put("panel_sha256",before);
                    BasicFileAttributes meta=Files.readAttributes(calls,BasicFileAttributes.class);
                    var r=GvcfSexCheck.analyze(panel,calls,min,rate);
                    BasicFileAttributes after=Files.readAttributes(calls,BasicFileAttributes.class);
                    if (!before.equals(hash(panel)) || meta.size()!=after.size()
                            || !meta.lastModifiedTime().equals(after.lastModifiedTime())
                            || !Objects.equals(meta.fileKey(),after.fileKey()))
                        throw new IOException("Input changed during analysis. Use stable files");
                    status=r.classification().equals("NO_RESULT") ? "no_result" : "completed";
                    notes(r,warnings);
                    try (var w=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
                        row(w,"sample panel_sites eligible called heterozygous absent filtered missing haploid mismatched expected ratio call_rate classification reason".split(" "));
                        row(w,new String[]{r.sample(),""+r.panelSites(),""+r.eligible(),""+r.called(),""+r.heterozygous(),
                                ""+r.absent(),""+r.filtered(),""+r.missing(),""+r.haploid(),""+r.mismatched(),
                                r.expected().stripTrailingZeros().toPlainString(),r.ratio(),r.callRate(),r.classification(),r.reason()});
                    }
                } catch (Exception e) {
                    Files.deleteIfExists(dir.resolve("summary.tsv"));
                    boolean skip=e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                    code[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.clear();
                    warnings.add((skip?"SKIP3. ANALYSIS SKIPPED. Restore readable --input and --panel files. "
                            :"FAIL2. ANALYSIS FAILED. Check the panel, called VCF and options. ")
                            +Objects.toString(e.getMessage(),e.getClass().getSimpleName())
                            +". See gvcf-sexcheck --help and retry in a new directory.");
                }
                manifest.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# Chromosome X sample QC — "+status
                        +"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+opts.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. "+e.getMessage()+". See gvcf-sexcheck --help. Use a new output directory.");
            return 2;
        }
    }

    private static Path file(Map<String,String> opts,String k) throws IOException {
        String path=opts.get(k);
        if (path==null || path.isBlank() || !Files.isRegularFile(Path.of(path)) || !Files.isReadable(Path.of(path)))
            throw new NoSuchFileException("Missing or unreadable --"+k);
        return Path.of(path);
    }

    private static void notes(GvcfSexCheck.Result r,List<String> warnings) {
        if (r.classification().equals("NO_RESULT"))
            warnings.add("NO_RESULT. "+r.reason()+" Do not interpret this ratio. Check panel overlap and supply diploid calls at all target sites.");
        if (r.classification().equals("UNDETERMINED"))
            warnings.add("UNDETERMINED. The ratio lies between 0.3 and 0.7 inclusive. Review sample and panel QC.");
        if (r.called()!=r.eligible())
            warnings.add("Only "+r.called()+" of "+r.eligible()+" eligible sites contributed. Review exclusions, assembly, allele matching and callability. Variant-only VCFs can bias this ratio.");
        warnings.add("Independent R047 calculation. Verify build, panel size, masking, population frequencies and thresholds. The original SNP list and script are unavailable. A small panel can yield unstable results.");
        warnings.add("Use the reported category for sample QC only. It cannot establish gender identity or diagnose a chromosome condition. Keep results private.");
    }
}
