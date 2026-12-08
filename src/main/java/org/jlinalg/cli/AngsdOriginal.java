/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** The version-pinned ANGSD count writer and both male-X contamination estimators. */
final class AngsdOriginal {
    private AngsdOriginal() {}
    static final String HELP="""
            angsd original (--bam FILE [--region X:5000000-154900000] | --counts FILE.icnts.gz)
              --hapmap FILE --out NEW [--revision 0.935|0.944] [--runtime DIR]
              [--min-mapq N] [--min-baseq N] [--count-threads N] [--trim N]
              [--min-maf F] [--start N] [--stop N] [--min-depth N] [--max-depth N]
              [--skip-transitions true|false] [--threads N] [--seed N] [--max-jackknife N]
              [--skip-ml true|false] [--print-counts true|false] [--timeout-seconds N]
            Uses one indexed male-X BAM or its little-endian ANGSD simple counts. Choose a HapMap
            for the matching assembly. BAM defaults match the EAGER human analysis (hg19, Q30/MQ30).
            Install with sh tools/literature/angsd/install_runtime.sh REVISION NEW_DIRECTORY.
            OMICSMATIC_ANGSD_RUNTIME can select an installed directory. A seed of zero uses the clock.
            Both source likelihoods and both approaches are printed, including ML and MoM jackknives.
            The upstream single-thread ML jackknife is unreliable. Use --threads 2 for its threaded implementation.
            """;
    private static final Set<String> OPTIONS=Set.of("bam","counts","region","hapmap","out","revision","runtime","min-mapq",
            "min-baseq","count-threads","trim","min-maf","start","stop","min-depth","max-depth",
            "skip-transitions","threads","seed","max-jackknife","skip-ml","print-counts","timeout-seconds");
    private static final String RESTORE="Run sh tools/literature/angsd/install_runtime.sh REVISION NEW_DIRECTORY and pass --runtime NEW_DIRECTORY";
    private static final Pattern ESTIMATE=Pattern.compile("Method([12]): (old_llh|new_llh) Version: MoM:(\\S+) SE\\(MoM\\):(\\S+) ML:(\\S+) SE\\(ML\\):(\\S+)");
    private static final Pattern SITES=Pattern.compile("nSNP sites:\\s*(\\d+)");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && Set.of("-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ANGSD","original",options,out,err,(dir,m,w)->execute(options,dir,m,w));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See angsd original --help.");return 2;}
    }

    private static Path input(Map<String,String> o,String option) throws VariantScoreAnalysis.Unavailable {
        Path f=Path.of(FollowupSupport.required(o,option)).toAbsolutePath().normalize();
        if(!Files.isRegularFile(f)) throw new VariantScoreAnalysis.Unavailable("Missing --"+option+" "+f);
        return f;
    }

    private static Path binary(Path root,String relative,Properties receipt,Map<String,Object> manifest) throws IOException {
        Path f=root.resolve(relative);
        String name=f.getFileName().toString();
        if(!Files.isRegularFile(f) || !Files.isExecutable(f)) throw new VariantScoreAnalysis.Unavailable("Missing original "+name+". "+RESTORE);
        String sha=FollowupSupport.hash(f);
        if(!sha.equals(receipt.getProperty(name+".sha256"))) throw new VariantScoreAnalysis.Unavailable("Checksum mismatch for "+name+". "+RESTORE);
        manifest.put(name+"_sha256",sha);
        return f;
    }

    private static void execute(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean bam=o.containsKey("bam");
        if(bam==o.containsKey("counts")) throw new IllegalArgumentException("Choose one BAM or one precomputed simple counts file");
        if(!bam && !Collections.disjoint(o.keySet(),Set.of("region","min-mapq","min-baseq","trim","count-threads")))
            throw new IllegalArgumentException("Region, mapping/base quality, trimming and count threads apply at the BAM counting stage");
        String version=o.getOrDefault("revision","0.935");
        if(!Set.of("0.935","0.944").contains(version)) throw new IllegalArgumentException("Use revision 0.935 or 0.944");
        String selected=o.getOrDefault("runtime",System.getenv("OMICSMATIC_ANGSD_RUNTIME"));
        if(selected==null || selected.isBlank()) throw new VariantScoreAnalysis.Unavailable("ANGSD runtime is unavailable. "+RESTORE);
        Path root=Path.of(selected).toAbsolutePath().normalize(), proof=root.resolve("angsd-runtime.properties");
        var receipt=new Properties();
        if(!Files.isRegularFile(proof)) throw new VariantScoreAnalysis.Unavailable("Missing ANGSD runtime receipt. "+RESTORE);
        try(var stream=Files.newInputStream(proof)) {receipt.load(stream);}
        if(!version.equals(receipt.getProperty("revision"))) throw new VariantScoreAnalysis.Unavailable("ANGSD runtime revision differs. "+RESTORE);
        manifest.put("source_revision",version.equals("0.935")?"fe3546fd4a8cb1f7462799b38b0aac620ca40fe0":"32460d5932208f9bab12b26ba2bb1b0e8b4050d3");
        manifest.put("runtime",root.toString());
        Path estimator=binary(root,"misc/contamination",receipt,manifest);
        Path hapmap=input(o,"hapmap"), original=input(o,bam?"bam":"counts");
        String inputHash=FollowupSupport.hash(original), panelHash=FollowupSupport.hash(hapmap);
        manifest.put("input_sha256",inputHash);manifest.put("hapmap_sha256",panelHash);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",0,0,Integer.MAX_VALUE);
        Path counts=original;
        if(bam) {
            Path angsd=binary(root,"angsd",receipt,manifest);
            String region=o.getOrDefault("region","X:5000000-154900000");
            if(!region.matches("[^:,\\s]+(:[0-9]+-[0-9]+)?")) throw new IllegalArgumentException("Use one chromosome name or CHROM:START-STOP");
            int mapq=FollowupSupport.integer(o,"min-mapq",30,0,255), baseq=FollowupSupport.integer(o,"min-baseq",30,0,255);
            int threads=FollowupSupport.integer(o,"count-threads",1,1,1024), trim=FollowupSupport.integer(o,"trim",0,0,Integer.MAX_VALUE);
            String path=original.toString();
            if(List.of(path+".bai",path+".csi",path.replaceFirst("(?i)\\.bam$",".bai"),path.replaceFirst("(?i)\\.bam$",".csi"))
                    .stream().noneMatch(p->!p.equals(path) && Files.isRegularFile(Path.of(p))))
                throw new VariantScoreAnalysis.Unavailable("Missing BAM index. Run samtools index on "+original);
            var cmd=List.of(angsd.toString(),"-i",path,"-r",region,"-doCounts","1","-iCounts","1","-minMapQ",Integer.toString(mapq),
                    "-minQ",Integer.toString(baseq),"-P",Integer.toString(threads),"-trim",Integer.toString(trim),"-out","counts");
            manifest.put("counts_arguments",cmd.subList(1,cmd.size()));
            invoke(cmd,dir,dir.getParent().resolve("counter.log"),null,timeout);
            counts=dir.resolve("counts.icnts.gz");
            if(!Files.isRegularFile(counts)) throw new IOException("ANGSD omitted its counts file. Check the BAM contig, index and counter.log");
        }
        manifest.put("count_records",countRecords(counts));
        int threads=FollowupSupport.integer(o,"threads",1,1,1024), start=FollowupSupport.integer(o,"start",5000000,0,Integer.MAX_VALUE),
                stop=FollowupSupport.integer(o,"stop",154900000,0,Integer.MAX_VALUE), low=FollowupSupport.integer(o,"min-depth",2,1,Integer.MAX_VALUE),
                high=FollowupSupport.integer(o,"max-depth",200,1,Integer.MAX_VALUE), jack=FollowupSupport.integer(o,"max-jackknife",-1,-1,Integer.MAX_VALUE);
        double maf=FollowupSupport.number(o,"min-maf",0.05);
        if(!Double.isFinite(maf) || maf<0 || maf>0.5 || start>stop || low>high || jack==0)
            throw new IllegalArgumentException("Check the frequency, position, depth and positive jackknife limits (-1 selects all sites)");
        long seed=Long.parseLong(o.getOrDefault("seed","0"));
        if(seed<0) throw new IllegalArgumentException("Use a nonnegative seed");
        boolean skip=FollowupSupport.bool(o,"skip-ml",false);
        var cmd=new ArrayList<>(List.of(estimator.toString(),"-a",counts.toString(),"-h",hapmap.toString(),"-m",Double.toString(maf),
                "-b",Integer.toString(start),"-c",Integer.toString(stop),"-d",Integer.toString(low),"-e",Integer.toString(high),
                "-f",FollowupSupport.bool(o,"skip-transitions",false)?"1":"0","-p",Integer.toString(threads),"-s",Long.toString(seed),
                "-j",Integer.toString(jack),"-l",skip?"1":"0"));
        manifest.put("estimator_arguments",List.copyOf(cmd.subList(1,cmd.size())));
        Path log=dir.getParent().resolve("estimator.log");
        invoke(cmd,dir,log,null,timeout);
        parse(log,dir,manifest,warnings);
        if(skip) warnings.add("The original -l switch skips Method 1 likelihoods and returns a -1 sentinel. Method 2 still computes ML and its jackknife.");
        if(threads==1) warnings.add("The historical single-thread ML jackknife passes an incorrect optimizer context. Its ML standard errors can be unreliable. Rerun with --threads 2 and a fixed nonzero --seed.");
        if(FollowupSupport.bool(o,"print-counts",false)) {
            cmd.addAll(List.of("-k","1"));
            invoke(cmd,dir,dir.getParent().resolve("site-selection.log"),dir.resolve("source-counts.tsv"),timeout);
        }
        if(!inputHash.equals(FollowupSupport.hash(original)) || !panelHash.equals(FollowupSupport.hash(hapmap)))
            throw new IOException("Input data changed during ANGSD execution");
    }

    static long countRecords(Path counts) throws IOException {
        byte[] row=new byte[20];
        var ints=ByteBuffer.wrap(row).order(ByteOrder.LITTLE_ENDIAN);
        int previous=-1;
        long records=0;
        try(var in=new BufferedInputStream(new GZIPInputStream(Files.newInputStream(counts)))) {
            int n;
            while((n=in.readNBytes(row,0,row.length))>0) {
                if(n!=20 || ints.getInt(0)<=previous) throw new IOException("Expected complete, sorted, single-chromosome simple ANGSD count records");
                previous=ints.getInt(0);
                for(int i=4;i<20;i+=4) if(ints.getInt(i)<0) throw new IOException("Negative allele count in ANGSD simple counts");
                records++;
            }
        }
        return records;
    }

    private static void invoke(List<String> cmd,Path dir,Path diagnostic,Path output,int timeout) throws Exception {
        var b=new ProcessBuilder(cmd).directory(dir.toFile());
        if(output==null) b.redirectErrorStream(true).redirectOutput(diagnostic.toFile());
        else b.redirectError(diagnostic.toFile()).redirectOutput(output.toFile());
        Process process=b.start();
        try {
            if(timeout>0 && !process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("ANGSD timed out. Inspect "+diagnostic.getFileName()+" and increase --timeout-seconds");
            if(process.waitFor()!=0) throw new IOException("Original ANGSD exited "+process.exitValue()+". Inspect "+diagnostic.getFileName());
        } finally {if(process.isAlive()) process.destroyForcibly().waitFor();}
    }

    private static void parse(Path log,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        int rows=0;
        boolean nonfinite=false;
        try(var input=Files.newBufferedReader(log); var table=VariantScoreAnalysis.output(dir,"estimates.tsv","method","likelihood","mom","se_mom","ml","se_ml")) {
            for(String line;(line=input.readLine())!=null;) {
                var sites=SITES.matcher(line);
                if(sites.find()) manifest.put("selected_snp_sites",Integer.parseInt(sites.group(1)));
                var m=ESTIMATE.matcher(line);
                if(m.find()) {
                    table.printRecord(m.group(1),m.group(2),m.group(3),m.group(4),m.group(5),m.group(6));
                    rows++;
                    for(int i=3;i<=6;i++) {String value=m.group(i).toLowerCase(Locale.ROOT);nonfinite|=value.contains("nan")||value.contains("inf");}
                }
            }
        }
        if(rows!=4) throw new IOException("Expected four original ANGSD estimator rows. Inspect estimator.log for the source diagnostic");
        if(nonfinite) warnings.add("ANGSD produced non-finite estimates or errors. Check the retained SNPs, depth, flanking counts and allele-frequency panel before interpretation.");
    }
}
