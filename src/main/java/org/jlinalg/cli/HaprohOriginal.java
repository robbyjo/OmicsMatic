/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs a source-verified installation of hapROH in a private, transactional output directory. */
final class HaprohOriginal {
    private HaprohOriginal() {}

    static final String HELP = """
        haproh original --target PREFIX_OR_HDF5 --iid SAMPLE --reference CHR_PREFIX --meta FILE --out NEW
          [--chroms 1,2,22] [--target-format eigenstrat|hdf5|hdf5-by-chromosome] [--lowmem true|false]
          [--python EXECUTABLE] [--threads N] [--n-ref N] [--seed N] [--timeout-seconds N]
          [--emission haploid|diploid_gt|readcount|readcount_contam] [--post-model Standard|MMR]
          [--readcounts true|false] [--diploid-ref true|false] [--random-allele true|false]
          [--save-full true|false] [--exclude-pops CSV] [--contam-pops CSV] [--contamination FRACTION]
          [--error-rate N] [--ref-error-rate N] [--roh-in N] [--roh-out N] [--roh-jump N]
          [--cutoff-post N] [--max-gap N] [--initial-min N] [--final-min N] [--min-len1 N]
          [--min-len2 N] [--downsample N]
        Calls autosomal ROH with the authors' hapROH 0.70. The default covers chromosomes 1–22.
        For Eigenstrat, give the shared .geno/.snp/.ind prefix. HDF5-by-chromosome reads
        IID.chrN.hdf5 from the target directory. References are PREFIX1.hdf5 through PREFIX22.hdf5.
        Dense mode reads calldata/GT; low-memory mode reads calldata/GTbinary. Lengths are Morgans.
        Results include per-chromosome map, marker positions, posterior0.csv, roh.csv and a combined CSV.
        Set --python or OMICSMATIC_HAPROH_PYTHON to the interpreter for your private installation.
        """;
    private static final String INSTALL = "Run sh tools/literature/haproh/install_runtime.sh /path/to/new/venv on Linux "
            + "with Python 3.12 and a C compiler, then supply --python /path/to/new/venv/bin/python";
    private static final Map<String,String> DEFAULTS = Map.ofEntries(
            Map.entry("emission","haploid"), Map.entry("target-format","eigenstrat"), Map.entry("post-model","Standard"),
            Map.entry("chroms","1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22"),
            Map.entry("exclude-pops",""), Map.entry("contam-pops","CEU"), Map.entry("n-ref","2504"), Map.entry("threads","1"),
            Map.entry("readcounts","false"),Map.entry("lowmem","false"),Map.entry("save-full","false"),
            Map.entry("diploid-ref","true"),Map.entry("random-allele","true"),Map.entry("error-rate","0.01"),
            Map.entry("ref-error-rate","0"),Map.entry("roh-in","1"),Map.entry("roh-out","20"),Map.entry("roh-jump","300"),
            Map.entry("cutoff-post","0.999"),Map.entry("max-gap","0.005"),Map.entry("initial-min","0.02"),
            Map.entry("final-min","0.04"),Map.entry("min-len1","0.02"),Map.entry("min-len2","0.04"),
            Map.entry("downsample","0"),Map.entry("contamination","0"));
    private static final Set<String> BOOLEAN = Set.of("lowmem","save-full","readcounts","diploid-ref","random-allele");
    private static final Set<String> FRACTIONS = Set.of("error-rate","ref-error-rate","cutoff-post","contamination");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && (args[0].equals("--help") || args[0].equals("-h"))) { out.print(HELP); return 0; }
        if (args.length==1 && args[0].equals("--version")) { out.println("hapROH 0.70"); return 0; }
        try {
            var allowed = new HashSet<>(DEFAULTS.keySet());
            allowed.addAll(List.of("out","target","iid","reference","meta","seed","python","timeout-seconds"));
            var options=FollowupSupport.options(args,allowed);
            return VariantScoreAnalysis.execute("hapROH","original",options,out,err,
                    (dir,manifest,warnings)->execute(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See haproh original --help."); return 2;
        }
    }

    private static List<Integer> chromosomes(String text) {
        var result=new ArrayList<Integer>();
        for (String token:text.split(",",-1)) {
            int ch=Integer.parseInt(token);
            if (ch<1 || ch>22 || result.contains(ch)) throw new IllegalArgumentException("--chroms requires distinct autosomes 1 through 22");
            result.add(ch);
        }
        return result;
    }

    private static void execute(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var settings=new TreeMap<>(DEFAULTS);
        for (String k:settings.keySet()) if (o.containsKey(k)) settings.put(k,o.get(k));
        String iid=FollowupSupport.required(o,"iid");
        if (iid.equals(".") || iid.equals("..") || iid.contains("/") || iid.contains("\\") || iid.contains(":"))
            throw new IllegalArgumentException("--iid must be a sample ID and cannot contain path components");
        var chs=chromosomes(settings.get("chroms"));
        settings.put("chroms",String.join(",",chs.stream().map(String::valueOf).toList()));
        String format=settings.get("target-format");
        if (!Set.of("eigenstrat","hdf5","hdf5-by-chromosome").contains(format)) throw new IllegalArgumentException("Invalid --target-format");
        if (!Set.of("haploid","diploid_gt","readcount","readcount_contam").contains(settings.get("emission"))) throw new IllegalArgumentException("Invalid --emission");
        if (!Set.of("Standard","MMR").contains(settings.get("post-model"))) throw new IllegalArgumentException("Invalid --post-model");
        for (String k:BOOLEAN) FollowupSupport.bool(settings,k,false);
        for (String k:List.of("n-ref","threads")) FollowupSupport.integer(settings,k,1,1,Integer.MAX_VALUE);
        for (String k:List.of("error-rate","ref-error-rate","roh-in","roh-out","roh-jump","cutoff-post","max-gap","initial-min",
                "final-min","min-len1","min-len2","downsample","contamination")) {
            double value=FollowupSupport.number(settings,k,0);
            if (value<0 || (FRACTIONS.contains(k) && value>1)) throw new IllegalArgumentException("Invalid --"+k);
        }
        if (o.containsKey("seed")) {
            long seed=Long.parseLong(o.get("seed"));
            if(seed<0 || seed>4294967295L) throw new IllegalArgumentException("--seed must be a NumPy uint32");
            settings.put("seed",Long.toString(seed));
        }
        int timeout=o.containsKey("timeout-seconds")?FollowupSupport.integer(o,"timeout-seconds",1,1,Integer.MAX_VALUE):0;
        settings.put("iid",iid);
        for (String k:List.of("target","reference","meta")) settings.put(k,Path.of(FollowupSupport.required(o,k)).toAbsolutePath().normalize().toString());
        String target=settings.get("target"), ref=settings.get("reference");
        var inputs=new LinkedHashSet<Path>();
        inputs.add(Path.of(settings.get("meta")));
        switch (format) {
            case "eigenstrat" -> { for(String ext:List.of(".geno",".snp",".ind")) inputs.add(Path.of(target+ext)); }
            case "hdf5" -> inputs.add(Path.of(target));
            default -> chs.forEach(ch->inputs.add(Path.of(target).resolve(iid+".chr"+ch+".hdf5")));
        }
        if (ref.endsWith(".hdf5") && chs.size()!=1) throw new IllegalArgumentException("Use one --chroms value with a single reference HDF5 or supply a reference prefix");
        chs.forEach(ch->inputs.add(Path.of(ref.endsWith(".hdf5")?ref:ref+ch+".hdf5")));
        var hashes=new LinkedHashMap<String,String>();
        for(Path file:inputs) {
            if(!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing hapROH input "+file);
            hashes.put(file.toString(),FollowupSupport.hash(file));
        }
        manifest.put("scientific_input_sha256",hashes);
        String python=o.getOrDefault("python",System.getenv().getOrDefault("OMICSMATIC_HAPROH_PYTHON","python3"));
        if(python.contains("/") || python.contains("\\")) python=Path.of(python).toAbsolutePath().toString();
        Path temp=Files.createDirectory(dir.resolve(".runtime"));
        try {
            for (String file:List.of("call_original.py","source-files.json")) {
                try(var in=HaprohOriginal.class.getResourceAsStream("/org/jlinalg/omics/haproh/"+file)) {
                    if(in==null) throw new VariantScoreAnalysis.Unavailable("Reinstall OmicsMatic with the hapROH runtime bridge");
                    Files.copy(in,temp.resolve(file));
                }
            }
            Path probe=dir.getParent().resolve("runtime.log");
            if(invoke(python,List.of("--probe"),dir,temp,probe,60)!=0) throw new VariantScoreAnalysis.Unavailable("hapROH 0.70 import or source verification failed. Read runtime.log. "+INSTALL);
            manifest.put("runtime",Files.readString(probe).strip());
            manifest.put("parameters",settings);
            var args=new ArrayList<String>();
            settings.forEach((k,v)->args.addAll(List.of("--"+k,v)));
            args.addAll(List.of("--out",dir.toAbsolutePath().toString()));
            Path log=dir.getParent().resolve("caller.log");
            if(invoke(python,args,dir,temp,log,timeout)!=0) throw new IOException("Original hapROH failed; inspect caller.log for its error and correct the input or reference format");
            Path combined=dir.resolve(iid+"_roh_full.csv");
            if(!Files.isRegularFile(combined)) throw new IOException("hapROH omitted its combined ROH table; inspect caller.log");
            long count;
            try(var lines=Files.lines(combined)) { count=lines.count()-1; }
            if(count<0) throw new IOException("hapROH combined result is missing its header");
            for(int ch:chs) {
                Path calls=dir.resolve(iid).resolve("chr"+ch);
                for(String name:List.of("roh.csv","map.csv","pos.csv","posterior0.csv"))
                    if(!Files.isRegularFile(calls.resolve(name))) throw new IOException("hapROH omitted "+name+" for chromosome "+ch+". See caller.log");
            }
            manifest.put("segments",count);
            if(count==0) warnings.add("hapROH completed with zero ROH intervals. Inspect callable markers and posterior0.csv for each chromosome.");
            for(Path file:inputs) if(!hashes.get(file.toString()).equals(FollowupSupport.hash(file)))
                throw new IOException("Input changed during hapROH analysis: "+file);
        } finally { FollowupSupport.removeTree(temp); }
    }

    private static int invoke(String python,List<String> args,Path dir,Path temp,Path log,int timeout) throws Exception {
        var command=new ArrayList<>(List.of(python,"-B",temp.resolve("call_original.py").toAbsolutePath().toString()));
        command.addAll(args);
        var builder=new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("MPLBACKEND","Agg");
        builder.environment().put("MPLCONFIGDIR",temp.resolve("plot-cache").toAbsolutePath().toString());
        Process proc;
        try { proc=builder.start(); }
        catch(IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot start Python "+python+". "+INSTALL); }
        try {
            if(timeout>0 && !proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("hapROH exceeded its time limit. Inspect "+log.getFileName()+" and increase --timeout-seconds");
            return proc.waitFor();
        } finally {
            if(proc.isAlive()) { proc.descendants().forEach(ProcessHandle::destroyForcibly); proc.destroyForcibly().waitFor(); }
        }
    }
}
