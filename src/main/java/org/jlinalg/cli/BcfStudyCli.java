/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class BcfStudyCli {
    private BcfStudyCli() {}
    private static final Set<String> COMMON=Set.of("method","version","executable","timeout","out");
    private static final Map<String,Set<String>> METHODS=Map.of(
        "stats",Set.of("inputs","reference","targets","metrics"),
        "merge",Set.of("inputs","sites","engine","build","dbsnp","dbsnp-release"),
        "exome-qc",Set.of("input","inputs","policy","balance","build","withdrawals"),
        "summarize",Set.of("input","build","dbsnp","dbsnp-release"),
        "filter",Set.of("input","biallelic","snps-only","min-r2","r2-tag","regions","id-format"),
        "normalize",Set.of("input","reference"),
        "consensus",Set.of("input","reference","sample","haplotype","snps-only","region","strand"),
        "roh",Set.of("input","sample","af-tag","default-af","gt-phred","threads","min-bp","min-quality","genome-bp"),
        "split-vep",Set.of("input","transcripts","plugin"));
    private static final Set<String> EDITIONS=Set.of("1.9","1.10","1.11","1.12","1.14","1.15.1","1.16","1.20","1.21");
    private static final String HELP="""
        bcftools-study --method METHOD --version EDITION --out NEW [--executable PATH]
          stats --version 1.9 --inputs pairs.tsv --reference FASTA [--targets sites.bed] [--metrics metrics.tsv]
            R047 local genotype comparison. Pairs header: chromosome, first, second, sample (tabs).
            Use indexed VCF.gz or BCF and an uncompressed FASTA with .fai. Use one matched ID
            or - for identical sample sets. Optional plain BED selects record positions.
            See docs/literature/bcftools-concordance.md. Keep verbose reports private.
          merge --inputs paths.txt [--sites union|exact-shared] [--engine upstream|native]
            Native GT projection requires --version 1.9 --build GRCh37|GRCh38. Use sorted, normalized VCFs.
            Optional --dbsnp sites.vcf.gz --dbsnp-release 142 appends exact allele rs IDs.
            Review WARNINGS.md before using the sample and variant counts. See docs/literature/bcftools-native-merge.md.
          exome-qc --version 1.10.2 --policy p154-paper|deeprvat-1.0.0 --build GRCh37|GRCh38
            --withdrawals FILE|none (--input VCF or --inputs shards.txt)
            Use --balance alt-total|alt-ref for p154-paper only. Provide normalized autosomal GT, DP and AD.
            The policies disagree on masking, allelic balance, sample exclusions and coverage.
            Inspect WARNINGS.md and docs/literature/bcftools-exome-qc.md before using the projection.
          summarize --version 1.9 --input VCF --build GRCh37|GRCh38 [--dbsnp sites.vcf --dbsnp-release 142]
            Native single-cohort GT summaries, same projection and controls as native merge.
          filter --input VCF [--biallelic true] [--snps-only true] [--r2-tag R2 --min-r2 0.8]
                            [--regions BED] [--id-format FORMAT]
          normalize --input VCF --reference INDEXED_FASTA
          consensus --input PHASED_VCF --reference FASTA --sample NAME --haplotype 1|2
                    [--region CHROM:START-END] [--strand +|-] [--snps-only true]
          roh --input VCF [--sample NAME] [--af-tag TAG] [--default-af 0.4] [--gt-phred PHRED]
                          [--threads N] [--min-bp BP] [--min-quality PHRED] [--genome-bp DENOMINATOR]
          split-vep --input VEP_VCF --transcripts TRANSCRIPT_MAP [--plugin SPLIT_VEP_LIBRARY]
        Edition defaults to 1.21. Supported editions: 1.9, 1.10, 1.11, 1.12, 1.14, 1.15.1, 1.16, 1.20, 1.21.
        Merge inputs are one path per line, relative to the list. Biallelic INFO/R2 and ROH length cutoffs are strict.
        ROH quality cutoff is inclusive. Omitting --gt-phred preserves the upstream likelihood model.
        Missing runtime or plugin: exit 3. Invalid inputs or a failed operation: exit 2. See WARNINGS.md.
        """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            // This command already avoids a general run log. Accept the standalone
            // switch without enabling logging for sample names, file paths or options.
            var standalone = new ArrayList<>(Arrays.asList(args));
            int flag = standalone.indexOf("--no-log");
            if (flag>=0 && flag%2==0) {
                standalone.remove(flag);
                args = standalone.toArray(String[]::new);
            }
            var allowed=new HashSet<>(COMMON);METHODS.values().forEach(allowed::addAll);
            var o=options(args,allowed);String method=required(o,"method"),version=o.getOrDefault("version","1.21");
            boolean exome = "exome-qc".equals(method);
            if (!METHODS.containsKey(method) || (!exome && !EDITIONS.contains(version))) throw new IOException("Unknown method or edition. See bcftools-study --help");
            var valid=new HashSet<>(COMMON);valid.addAll(METHODS.get(method));
            if (!valid.containsAll(o.keySet())) throw new IOException("An option does not apply to "+method);
            if (exome) return BcfExomeQc.run(o,out,err);
            if ("summarize".equals(method)) return BcfNativeMerge.run(o,out,err);
            if ("merge".equals(method)) {
                String engine = o.getOrDefault("engine","upstream");
                if (engine.equals("native")) return BcfNativeMerge.run(o,out,err);
                if (!engine.equals("upstream") || o.containsKey("build") || o.containsKey("dbsnp") || o.containsKey("dbsnp-release"))
                    throw new IOException("Choose --engine native for --build and dbSNP options, or upstream without them.");
            }
            if ("stats".equals(method)) return BcfConcordance.run(o,out,err);
            int[] code={0};
            externalTransaction(o,"bcftools-"+method,(dir,manifest)->{
                boolean unavailable=false;
                try {
                    Path exe=Path.of(o.getOrDefault("executable",System.getProperty("user.home")+
                                   "/.local/opt/omicsmatic/bcftools-studies/"+version+"/bin/bcftools")).toAbsolutePath();
                    if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) {unavailable=true;throw new IOException("Missing BCFtools at "+exe);}
                    var job=new BcfStudyRun(o,dir,exe.toString(),manifest);
                    job.track(exe);
                    try {
                        Path probe=dir.resolve("version.txt");job.call("version",probe,"--version");
                        if (!Files.readAllLines(probe).contains("bcftools "+version)) throw new IOException("Expected BCFtools "+version);
                    } catch (IOException failure) {unavailable=true;throw failure;}
                    switch(method) {
                        case "merge" -> job.merge();
                        case "normalize" -> job.norm();
                        case "filter" -> job.filter();
                        case "consensus" -> job.consensus();
                        case "roh" -> job.roh();
                        case "split-vep" -> {
                            Path plugin=Path.of(o.getOrDefault("plugin",exe.getParent().getParent().resolve("plugins/split-vep.so").toString())).toAbsolutePath();
                            if (!Files.isRegularFile(plugin)) {unavailable=true;throw new IOException("Missing matching split-vep plugin: "+plugin);}
                            job.splitVep(plugin);
                        }
                        default -> throw new IOException("Unknown method");
                    }
                    RegenieRuntime.verify(job.hashes);job.cleanWork();
                    var hashes=new TreeMap<String,String>();job.hashes.forEach((path,digest)->hashes.put(path.toString(),digest));
                    manifest.put("input_sha256",hashes);manifest.put("release",version);
                    if (!job.warnings.isEmpty()) {
                        String warning=String.join("\n",job.warnings)+"\n";Files.writeString(dir.resolve("WARNINGS.md"),warning);err.print(warning);
                    }
                    manifest.put("analysis_status",job.warnings.isEmpty()?"completed":"completed-with-warnings");
                    manifest.put("result_admitted",true);out.println("BCFtools study results: "+o.get("out"));
                } catch(Exception ex) {
                    NativeToolSupport.quarantine(dir);code[0]=unavailable?3:2;
                    String action=unavailable?"Install the selected BCFtools release and matching plugin if required. Set --executable or --plugin and retry in a new directory.":
                        "Inspect the named partial stage log, sample and allele definitions, reference build and input files. Retry in a new output directory.";
                    String warning=(unavailable?"SKIPPED ANALYSIS. ":"BCFTOOLS FAILED. ")+ex.getMessage()+"\n"+action+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),warning);err.print(warning);
                    manifest.put("analysis_status",unavailable?"skipped-dependency-unavailable":"failed");manifest.put("result_admitted",false);
                }
            });
            return code[0];
        } catch(Exception failure) {err.println("BCFTOOLS FAILED. "+failure.getMessage());return 2;}
    }
}
