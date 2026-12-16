/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** An external, unmodified COMBINE-lab estimator and its indexed-BAM likelihood caller. */
final class LcmlkinOriginal {
    static final String HELP = """
            lcmlkin estimate-original --vcf FILE[.gz] --out NEW [--likelihood-scale raw|log|phred]
              [--genotype all|best --threads 1 --executable FILE --timeout-seconds N]
            Reads independent biallelic SNPs, diploid GT and three GLs (raw or log10) or PLs (phred).
            Writes the genuine v0.5.0 relatedness.tsv: k0_hat, k1_hat, k2_hat, pi_HAT and nbSNP per pair.
            lcmlkin call-original --bams LIST --sites SNP.tsv --out NEW --script SNPbam2vcf.py
              [--python PYTHON2 --timeout-seconds N]
            Each BAM must be indexed and contain one distinct sample. List paths resolve from the list.
            Sites have four tab-separated columns: chromosome, one-based position, REF, ALT, without a header.
            Writes the authors' genotypes.vcf with raw GLs. See docs/literature/lcmlkin/ORIGINAL.md.
            """;
    static final String SCRIPT_SHA = "3286d995812e0d4b2fde4258a86d0521b485788ab297f5673c837073bfdc1db6";
    static final String HEADER = "Ind1\tInd2\tk0_hat\tk1_hat\tk2_hat\tpi_HAT\tnbSNP";
    private static final Set<String> ESTIMATE = Set.of("vcf","out","likelihood-scale","genotype","threads","executable","timeout-seconds");
    private static final Set<String> CALL = Set.of("bams","sites","out","script","python","timeout-seconds");
    private LcmlkinOriginal() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h").contains(args[0])) {
            out.print(HELP); out.print(LcmlkinNative.HELP); return 0;
        }
        if (args[0].equals("estimate")) return LcmlkinNative.run(args,out,err);
        boolean call = args[0].equals("call-original");
        if (!call && !args[0].equals("estimate-original")) { err.println("FAIL2. See lcmlkin --help."); return 2; }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),call ? CALL : ESTIMATE);
            return VariantScoreAnalysis.execute("lcmlkin",args[0],opts,out,err,(work,manifest,warnings)->{
                int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,604800);
                if (call) call(opts,work,manifest,warnings,timeout);
                else estimate(opts,work,manifest,warnings,timeout);
            });
        } catch (IllegalArgumentException e) { err.println("FAIL2. " + e.getMessage() + ". See lcmlkin --help."); return 2; }
    }

    private static Path input(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" "+path);
        return path;
    }

    private static void estimate(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings,int timeout) throws Exception {
        String scale=o.getOrDefault("likelihood-scale","raw"),mode=o.getOrDefault("genotype","all");
        if (!Set.of("raw","log","phred").contains(scale) || !Set.of("all","best").contains(mode))
            throw new IOException("Choose --likelihood-scale raw|log|phred and --genotype all|best");
        int threads=FollowupSupport.integer(o,"threads",1,1,256);
        Path source=input(o,"vcf");
        String exe=FollowupSupport.executable(o.getOrDefault("executable","lcmlkin"));
        Path banner=work.resolve("version.txt");
        invoke(List.of(exe,"--version"),work,banner,Math.min(timeout,60),"Install COMBINE-lab lcMLkin and select --executable");
        if (!Files.readString(banner).strip().matches("(?s).*\\bversion:\\s*v0\\.5\\.0"))
            throw new VariantScoreAnalysis.Unavailable("Expected lcMLkin v0.5.0. Select the source build in ORIGINAL.md with --executable");
        Files.delete(banner);
        manifest.put("runtime",exe); manifest.put("runtime_version","v0.5.0"); manifest.put("threads",threads);
        manifest.put("likelihood_scale",scale); manifest.put("genotype",mode); manifest.put("vcf_sha256",FollowupSupport.hash(source));
        Path plain=source;
        if (gzipped(source)) {
            plain=work.resolve("input.vcf");
            try (var in=new java.util.zip.GZIPInputStream(Files.newInputStream(source))) { Files.copy(in,plain); }
        }
        var axes=LcmlkinVcf.inspect(plain,scale);
        if (axes.samples().size()<2) throw new VariantScoreAnalysis.Unavailable("At least two samples are required for pairwise estimates");
        if (axes.polymorphic()==0) throw new VariantScoreAnalysis.Unavailable("No polymorphic SNP supports estimation. Supply a segregating panel with calls");
        Path table=work.resolve("relatedness.tsv");
        invoke(List.of(exe,"-i",plain.toString(),"-o",table.toString(),"-g",mode,"-l",scale,"-t",Integer.toString(threads)),
                work,work.getParent().resolve("upstream.log"),timeout,"Install lcMLkin and select --executable");
        long empty=checkTable(table,axes);
        manifest.put("sample_count",axes.samples().size());manifest.put("variant_count",axes.rows());manifest.put("polymorphic_snps",axes.polymorphic());
        manifest.put("zero_site_pairs",empty);
        if (empty>0) warnings.add(empty+" pairs had nbSNP=0. Their printed coefficient values have no supporting loci and must be excluded from interpretation.");
        if (!plain.equals(source)) Files.delete(plain);
        warnings.add("lcMLkin v0.5.0 calculates allele frequencies from all called genotypes in this exact input cohort. Keep the full intended panel when comparing pairs. pi_HAT is the relationship coefficient k1/2+k2.");
    }

    private static boolean gzipped(Path p) throws IOException {
        try (var in=Files.newInputStream(p)) { return in.read()==31 && in.read()==139; }
    }

    static long checkTable(Path table,LcmlkinVcf.Panel panel) throws IOException {
        var indices=new HashMap<String,Integer>(); for(int i=0;i<panel.samples().size();i++)indices.put(panel.samples().get(i),i);
        var seen=new HashSet<Long>();long empty=0;
        try(var r=Files.newBufferedReader(table)) {
            if (!HEADER.equals(r.readLine())) throw new IOException("Missing expected seven-column original relatedness header. Inspect upstream.log");
            for(String line;(line=r.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if(v.length!=7) throw new IOException("Invalid original pair field count");
                Integer a=indices.get(v[0]),b=indices.get(v[1]);
                if(a==null || b==null || a>=b || !seen.add(((long)a<<32)|b))throw new IOException("Duplicate, reversed or unknown original pair");
                long n=Long.parseLong(v[6]);
                if(n<0 || n>panel.polymorphic()) throw new IOException("Invalid original nbSNP");
                if(n==0) {empty++;continue;}
                double[] k=new double[4];
                for(int i=0;i<4;i++) {
                    k[i]=Double.parseDouble(v[i+2]);
                    if(!Double.isFinite(k[i]) || k[i]<0 || k[i]>1) throw new IOException("Invalid coefficient for "+v[0]+" and "+v[1]+". Inspect likelihoods and upstream.log");
                }
                if(Math.abs(k[0]+k[1]+k[2]-1)>0.00151 || Math.abs(k[1]*0.5+k[2]-k[3])>0.00126)
                    throw new IOException("Original coefficients violate the rounded pair identities");
            }
        }
        if(seen.size()!=(long)indices.size()*(indices.size()-1)/2)throw new IOException("Incomplete original pair table. Inspect upstream.log and retry with --threads 1");
        return empty;
    }

    private static void call(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings,int timeout) throws Exception {
        Path bams=input(o,"bams"),sites=input(o,"sites"),script=input(o,"script"),roster=work.resolve("input-bams.txt");
        if(!FollowupSupport.hash(script).equals(SCRIPT_SHA)) throw new VariantScoreAnalysis.Unavailable("Select the exact original SNPbam2vcf.py from the source commit documented in ORIGINAL.md");
        var samples=new ArrayList<String>();var bamPaths=new ArrayList<String>();var bamHashes=new LinkedHashMap<String,String>();
        try(var list=Files.newBufferedReader(bams)) {
            for(String line;(line=list.readLine())!=null;) {
                if(line.isBlank())continue;
                Path bam=bams.getParent().resolve(line.strip()).normalize();
                if(!Files.isRegularFile(bam))throw new VariantScoreAnalysis.Unavailable("Restore indexed BAM "+bam);
                try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam)) {
                    if(!reader.hasIndex())throw new VariantScoreAnalysis.Unavailable("Index "+bam+" with samtools index");
                    String sample=sampleFromHeader(reader.getFileHeader());
                    if(samples.contains(sample))throw new IOException("Duplicate first RG:SM sample "+sample+" in BAM list");
                    samples.add(sample);bamPaths.add(bam.toString());bamHashes.put(bam.toString(),FollowupSupport.hash(bam));
                }
            }
        }
        if(samples.isEmpty()) throw new VariantScoreAnalysis.Unavailable("The indexed BAM roster is empty");
        long targets=LcmlkinVcf.targets(sites);
        Files.write(roster,bamPaths);
        String python=FollowupSupport.executable(o.getOrDefault("python","python2"));
        Path check=work.resolve("python-version.txt");
        invoke(List.of(python,"-c","import sys;print(sys.version_info[0]);import numpy,pysam;print(numpy.__version__);print(pysam.__version__)"),
                work,check,Math.min(60,timeout),"Select Python 2.7 with NumPy and pysam using --python",true);
        var versions=Files.readAllLines(check);
        if(versions.size()!=3 || !versions.get(0).equals("2"))throw new VariantScoreAnalysis.Unavailable("Select Python 2.7 with NumPy and pysam using --python");
        m.put("python_runtime",python);m.put("numpy",versions.get(1));m.put("pysam",versions.get(2));m.put("script_sha256",SCRIPT_SHA);
        Path vcf=work.resolve("genotypes.vcf");invoke(List.of(python,script.toString(),roster.toString(),vcf.toString(),sites.toString()),work,
                work.getParent().resolve("upstream.log"),timeout,"Select the original caller and Python 2.7 environment");
        var panel=LcmlkinVcf.inspect(vcf,"raw");
        if(!samples.equals(panel.samples()) || panel.rows()>targets)throw new IOException("Output sample axis or site count differs from original caller inputs");
        Files.delete(check);Files.delete(roster);
        m.put("sites_sha256",FollowupSupport.hash(sites));m.put("bam_roster_sha256",FollowupSupport.hash(bams));
        m.put("bam_sha256",bamHashes);m.put("samples",samples);m.put("target_sites",targets);m.put("emitted_sites",panel.rows());
        if(panel.rows()<targets)warnings.add("The original helper emitted "+panel.rows()+" of "+targets+" requested positions. Check read coverage, quality and contig identifiers.");
    }

    static String sampleFromHeader(htsjdk.samtools.SAMFileHeader header) throws IOException {
        var groups=header.getReadGroups();
        if(groups.isEmpty() || groups.get(0).getSample()==null || groups.get(0).getSample().isBlank())
            throw new IOException("The author helper requires SM on the first @RG. Annotate a verified single-specimen BAM with its known sample ID");
        String sample=groups.get(0).getSample();
        for(var group:groups) {
            String id=group.getSample();
            if(id!=null && !id.isBlank() && !sample.equals(id))
                throw new IOException("This BAM declares multiple sample IDs. Supply a single-specimen BAM for "+sample);
        }
        return sample;
    }

    private static void invoke(List<String> cmd,Path dir,Path log,int timeout,String action) throws Exception {
        invoke(cmd,dir,log,timeout,action,false);
    }
    private static void invoke(List<String> cmd,Path dir,Path log,int timeout,String action,boolean prerequisite) throws Exception {
        Process process;
        try { process=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch(IOException e){throw new VariantScoreAnalysis.Unavailable(action+": "+e.getMessage());}
        try {
            if(!process.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Timed out after "+timeout+" seconds. Increase --timeout-seconds or inspect "+log.getFileName());
            if(process.exitValue()!=0) {
                String msg=action+". Exit "+process.exitValue()+". "+log.getFileName();
                if(prerequisite)throw new VariantScoreAnalysis.Unavailable(msg); else throw new IOException(msg);
            }
        } finally {
            if(process.isAlive()){process.descendants().forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();process.waitFor();}
        }
    }
}
