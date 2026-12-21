/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Reproduce ldsc_wrapper.py's triangular, self-inclusive regressions and displayed precision. */
final class SmtLdsc {
    private SmtLdsc() {}

    static void run(boolean extract,List<Path> inputs,List<String> names,Map<String,String> opts,
                    Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        if (names.stream().map(s->s.toLowerCase(Locale.ROOT)).distinct().count()!=names.size())
            throw new IOException("Use distinct trait names even on case-insensitive filesystems");
        boolean all=FollowupSupport.bool(opts,"all-n",false);
        double[] n;
        if (opts.containsKey("n")) {
            if (all || (extract && opts.containsKey("files")))
                throw new IOException("Choose explicit --n or sample size inference");
            n=SmtCli.vector(opts,"n",names.size());
            meta.put("sample_size_method","explicit");
        } else {
            var sources=extract?SmtCli.paths(opts,"files"):inputs;
            if (sources.size()!=names.size()) throw new IOException("Supply one summary file per trait or --n");
            n=new double[names.size()];
            var hashes=new ArrayList<String>();
            for (int i=0;i<n.length;i++) {
                if (extract && !opts.containsKey("traits") && !SmtCli.stem(sources.get(i)).equals(names.get(i)))
                    throw new IOException("Match summary and log basenames in the same order or supply --traits");
                var pin=Pin.read(sources.get(i));
                n[i]=median(pin.path(),all);
                pin.check();
                hashes.add(pin.sha256());
            }
            meta.put("summary_sha256",hashes);
            meta.put("sample_size_method",all?"median_all":"median_first_100");
        }
        var sizes=new TreeMap<String,Double>();
        for (int i=0;i<n.length;i++) {
            if (!(n[i]>0 && Double.isFinite(n[i]))) throw new IOException("Supply a positive N for "+names.get(i));
            sizes.put(names.get(i),n[i]);
        }
        Double scenario=null;
        if (opts.containsKey("simulation-rg")) {
            scenario=number(opts.get("simulation-rg"),"simulation-rg");
            if (Math.abs(scenario)>1 || names.size()!=2)
                throw new IOException("--simulation-rg is only for two simulated traits with a correlation in [-1,1]");
        }
        var logs=extract?inputs:estimate(inputs,names,n,opts,dir,meta,warnings);
        SmtLogs.extract(logs,names,dir,warnings);
        warnings.add("Check each LDSC log. The SMTpred wrapper selects the upper median of ALL observed h2 "
                +"lines per log for its first trait, including other phenotypes. Verify the paired SE and scale.");
        var rg=dir.resolve("ldsc_rgs.txt");
        if (Files.size(rg)==0) {
            if (scenario==null)
                throw new IOException("No estimated rG. Review the LDSC inputs. For a two-trait simulation only, "
                        +"supply its known --simulation-rg if the study fallback is intended");
            String msg="SIMULATION ONLY. Missing rG replaced with the supplied scenario "+scenario
                    +". The study's SE 0.1 and P 0.005 are placeholders. None is an estimate.";
            Files.writeString(rg,String.join("\t",names)+"\t"+scenario+"\t0.1\t0.005\n");
            Files.writeString(dir.resolve("SIMULATION_ONLY.txt"),msg+"\n");
            warnings.add(msg);
            meta.put("simulation_only",true);
        } else if (scenario!=null) {
            warnings.add("An estimated rG was available. The simulation fallback was unused.");
        }
        try (var r=Files.newBufferedWriter(dir.resolve("ldsc_ns.txt"))) {
            for (var e:sizes.entrySet()) r.write(e.getKey()+"\t"+e.getValue()+"\n");
        }
    }

    static double median(Path file,boolean all) throws IOException {
        double[] a=new double[100];
        int k=0;
        try (var r=FollowupSupport.textReader(file)) {
            String header=r.readLine();
            if (header==null) throw new IOException("Empty summary input "+file);
            var cols=Arrays.asList(header.strip().split("\\s+"));
            int n=cols.indexOf("N");
            if (n<0 || cols.lastIndexOf("N")!=n) throw new IOException("Require one N column or --n for "+file);
            while (all || k<100) {
                String line=r.readLine();
                if (line==null) break;
                if (line.isBlank()) continue;
                String[] row=line.strip().split("\\s+");
                if (row.length!=cols.size()) throw new IOException("Inconsistent columns in "+file);
                if (k==a.length) a=Arrays.copyOf(a,a.length*2);
                a[k++]=number(row[n],"N in "+file);
            }
        }
        if (k==0) throw new IOException("No sample sizes in "+file);
        Arrays.sort(a,0,k);
        return (a[(k-1)/2]+a[k/2])/2;
    }

    private static String prefix(Map<String,String> opts,String key) throws IOException {
        String raw=required(opts,key);
        if (raw.contains(",") || raw.contains("@")) throw new IOException("Use a single chromosome prefix for --"+key);
        Path path=Path.of(raw).toAbsolutePath().normalize();
        String base=path.toString();
        return Files.isDirectory(path) || raw.endsWith("/") || raw.endsWith(File.separator)?base+File.separator:base;
    }

    private static void runProcess(List<String> cmd,Path dir,String log,int timeout) throws Exception {
        Path trace=dir.resolve(log);
        int code=process(cmd,trace,dir,timeout);
        if (code!=0) {
            String why=diagnostic(trace);
            if (why.contains("ImportError") || why.contains("ModuleNotFoundError") || why.contains("SyntaxError"))
                throw new VariantScoreAnalysis.Unavailable("Supply compatible LDSC 1.0.1 Python 2.7 dependencies. "+why);
            throw new IOException("LDSC exited "+code+" during "+log+". "+why);
        }
    }

    private static List<Path> estimate(List<Path> files,List<String> names,double[] n,Map<String,String> opts,
                                       Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        Path root=Path.of(required(opts,"ldsc-dir")).toAbsolutePath().normalize();
        String python=FollowupSupport.executable(required(opts,"python"));
        var munge=Pin.read(root.resolve("munge_sumstats.py"));
        var ldsc=Pin.read(root.resolve("ldsc.py"));
        var list=input(opts,"snplist");
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,Integer.MAX_VALUE);
        String ref=prefix(opts,"ref-ld-chr"), weights=prefix(opts,"w-ld-chr");
        var pins=new LinkedHashMap<Path,Pin>();
        for (Pin p:List.of(munge,ldsc,list)) pins.put(p.path(),p);
        for (int chr=1;chr<=22;chr++) {
            for (String s:List.of(ref+chr+".l2.ldscore.gz",ref+chr+".l2.M_5_50",weights+chr+".l2.ldscore.gz")) {
                Path path=Path.of(s);
                if (!pins.containsKey(path)) pins.put(path,Pin.read(path));
            }
        }
        var hashes=new TreeMap<String,String>();
        for (Pin p:pins.values()) hashes.put(p.path().toString(),p.sha256());
        meta.put("ldsc_sources_sha256",hashes);
        if (!ldsc.sha256().equals("db62a866856abd47f29099d638093e6d84b0164beb39c7b1b20161e311d8a163"))
            warnings.add("Unverified LDSC release. Compare the log schema and results with bulik/ldsc 2fdeeb3 before use.");
        var versions=List.of(python,"-B","-c","import sys,numpy,pandas,scipy,bitarray; "
                +"print(sys.version); print((numpy.__version__,pandas.__version__,scipy.__version__,bitarray.__version__))");
        runProcess(versions,dir,"runtime.txt",timeout);
        var logs=new ArrayList<Path>();
        var sums=new ArrayList<String>();
        for (int i=0;i<n.length;i++) {
            String name=names.get(i);
            var cmd=List.of(python,"-B",munge.path().toString(),"--sumstats",files.get(i).toString(),
                    "--N",Double.toString(n[i]),"--merge-alleles",list.path().toString(),"--out",name);
            runProcess(cmd,dir,name+".munge.txt",timeout);
            Files.move(dir.resolve(name+".log"),dir.resolve(name+".munge.log"));
            String sum="./"+name+".sumstats.gz";
            if (!Files.isRegularFile(dir.resolve(sum))) throw new IOException("Missing munged statistics for "+name);
            sums.add(sum);
        }
        for (int i=0;i<n.length;i++) {
            String name=names.get(i);
            // The wrapper deliberately repeats the first file, including for the final self pair.
            String pairs=sums.get(i)+","+String.join(",",sums.subList(i,n.length));
            var cmd=List.of(python,"-B",ldsc.path().toString(),"--rg",pairs,
                    "--ref-ld-chr",ref,"--w-ld-chr",weights,"--out",name);
            runProcess(cmd,dir,name+".rg.txt",timeout);
            Path log=dir.resolve(name+".log");
            if (!Files.isRegularFile(log)) throw new IOException("Missing LDSC regression log for "+name);
            logs.add(log);
        }
        for (var p:pins.values()) p.check();
        warnings.add("Review the per-trait munge and regression logs before using the estimates. "
                +"The wrapper supplies a scalar N for weighting. Original LDSC uses per-SNP N when present.");
        return logs;
    }
}
