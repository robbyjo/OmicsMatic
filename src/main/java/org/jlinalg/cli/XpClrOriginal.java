/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Authenticated upstream Harding Python and Chen classic programs. */
final class XpClrOriginal {
    private XpClrOriginal() {}

    private static final String CLASSIC_SHA="dace20a4a157104642d95d78bcf7c62599639de242f4ae0bac46753a8e104f4e";
    private static final List<String> MEMBERS=List.of("bin/xpclr","xpclr/__init__.py","xpclr/util.py","xpclr/methods.py");
    private static final Map<String,List<String>> HARDING=Map.of(
        "1.0.0",List.of("bd33b0ea8245a6367deeeb8ac79a62f45601414baaa94012aa55058de9fe7eb3",
            "4807f046bea9c943e21c3a26e39debefe291641c0cea4bc3283c540b8df596e2","61ddc7f9ceb68d0a62ae3805b5364adbb23d3774ae31f2621b2d9e4c9d5ac3c8",
            "649bd0b6251c79c76cb67bd819c80bb2931b3edc25bb464255de75f2b4bbfd97"),
        "1.1.2",List.of("597c9d12ac9e1f1b96b0b94f276304557fabd867c2a8effd926d49299e763656",
            "802facb46e2d07f7584dba90c84099b8227cc8d8dfe4809be4e1ad445ce96d04","6a78e5428a891f3b81f48ed00dded13bbf3fe580e1f4fe6cee2bc84ac426fba7",
            "a7cc1c244d87dcb3e65a891a110e325ef2b3c8f4b538f42495db3fe8c17f0148"));
    private static final String LAUNCH="""
        import runpy, sys
        root, seed, expected = sys.argv[1:4]
        del sys.argv[1:4]
        sys.path.insert(0, root)
        try:
            import numpy, scipy, pandas, allel, xpclr
            if expected == '1.0.0':
                import inspect
                if 'fill' not in inspect.signature(allel.stats.ld.rogers_huff_r).parameters:
                    raise ImportError('Harding 1.0.0 needs historical scikit-allel with rogers_huff_r(fill=...)')
            print('STACK',sys.version.split()[0],numpy.__version__,scipy.__version__,pandas.__version__,allel.__version__,
                  xpclr.__version__,flush=True)
        except ImportError as exc:
            print('MISSING_DEPENDENCY',str(exc),file=sys.stderr)
            sys.exit(3)
        if xpclr.__version__ != expected:
            sys.exit('Different imported XP-CLR version')
        numpy.random.seed(int(seed))
        sys.argv[0] = root + '/bin/xpclr'
        runpy.run_path(sys.argv[0],run_name='__main__')
        """;
    private static final String HEADER="id\tchrom\tstart\tstop\tpos_start\tpos_stop\tmodelL\tnullL\tsel_coef\tnSNPs\tnSNPs_avail\txpclr\txpclr_norm";
    private static final String HELP="""
        xpclr scan-original --runtime-version 1.0.0|1.1.2 --source-dir HARDING_ROOT --python PYTHON --chr CHROM --out DIR
          --vcf FILE --samples-a OBJECT_IDS --samples-b REFERENCE_IDS | --map MAP --pop-a OBJECT_GENO --pop-b REFERENCE_GENO
          [--start BP --stop BP --size BP --step BP --min-snps N --max-snps N --ld R --rrate M_PER_BP --phased true|false --seed N]
        xpclr scan-legacy-original --runtime-version 1.0 --executable XPCLR --chr INTEGER --out DIR
          --map MAP --pop-a OBJECT_GENO --pop-b REFERENCE_GENO [--window-morgans M --max-snps N --grid-bp N --ld R --phased true|false]
        Both accept --timeout-seconds N. Harding defaults to seed 0 for repeatable NumPy sampling.
        Use -1 for missing Harding text alleles and 9 for classic. Map rows give ID, chromosome, Morgans, bp, REF, ALT.
        Classic genotype rows need space-delimited alleles and end with a space before the newline, as in the public archive.
        Harding 1.0.0 uses the stock defaults for LD, rate and SNP-count cutoffs. Its CLI cannot parse overrides numerically.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            boolean classic=args[0].equals("scan-legacy-original");
            if (!classic && !args[0].equals("scan-original")) throw new IllegalArgumentException("Select scan-original or scan-legacy-original");
            var keys=new HashSet<>(Set.of("out","runtime-version","map","pop-a","pop-b","chr","max-snps","ld","phased","timeout-seconds"));
            keys.addAll(classic?Set.of("executable","window-morgans","grid-bp"):
                Set.of("python","source-dir","vcf","samples-a","samples-b","start","stop","size","step","min-snps","rrate","seed"));
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("XPCLR",args[0],options,out,err,(work,manifest,warnings)->{
                if (classic) classic(options,work,manifest,warnings); else harding(options,work,manifest,warnings);
            });
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See xpclr --help.");return 2;}
    }

    private static Path file(Path path) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new VariantScoreAnalysis.Unavailable("Restore the readable file "+path);
        return path.toRealPath();
    }
    private static Path input(Map<String,String> opts,String key) throws IOException {
        return file(Path.of(FollowupSupport.required(opts,key)));
    }
    private static Path runtime(Map<String,String> opts,String key) throws IOException {
        if (!opts.containsKey(key)) throw new VariantScoreAnalysis.Unavailable("Supply --"+key+" for the selected original runtime");
        // Keep the path of a virtual environment's Python; resolving it selects the base installation.
        Path path=Path.of(opts.get(key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)||!Files.isExecutable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore the executable supplied to --"+key);
        return path;
    }

    private static double real(Map<String,String> opts,String key,double fallback,double max,boolean positive) {
        double v=Double.parseDouble(opts.getOrDefault(key,Double.toString(fallback)));
        if (!Double.isFinite(v)||v<0||v>max||(positive&&v==0)) throw new IllegalArgumentException("Invalid --"+key+" value");
        return v;
    }

    private static boolean phased(Map<String,String> opts) {
        String v=opts.getOrDefault("phased","false");
        if (!Set.of("true","false").contains(v)) throw new IllegalArgumentException("Use --phased true or false");
        return v.equals("true");
    }

    private static int integer(Map<String,String> o,String k,int fallback,int min) {
        return FollowupSupport.integer(o,k,fallback,min,Integer.MAX_VALUE);
    }

    private static BufferedReader reader(Path path) throws IOException {
        var in=new BufferedInputStream(Files.newInputStream(path));
        try {
            in.mark(2);boolean gz=in.read()==0x1f&&in.read()==0x8b;in.reset();
            return new BufferedReader(new InputStreamReader(gz?new GZIPInputStream(in):in,StandardCharsets.UTF_8));
        } catch (IOException e) {in.close();throw e;}
    }

    private static Set<String> roster(Path path,Set<String> header) throws IOException {
        var ids=new HashSet<String>();
        try(var in=Files.newBufferedReader(path)) {
            for(String line;(line=in.readLine())!=null;) {
                String id=line.strip();
                if (!header.contains(id)||!ids.add(id)) throw new IOException("Unknown, blank or repeated sample ID "+id+" in "+path.getFileName());
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply a nonempty sample list for each population");
        return ids;
    }

    private static void prepareVcf(Map<String,String> opts,List<String> cmd,Map<String,Object> manifest) throws IOException {
        Path vcf=input(opts,"vcf"),a=input(opts,"samples-a"),b=input(opts,"samples-b");
        Set<String> header=new HashSet<>();
        try(var in=reader(vcf)) {
            for(String line;(line=in.readLine())!=null;) {
                if (line.startsWith("##")) continue;
                String[] f=line.split("\t",-1);
                if(f.length<11||!f[0].equals("#CHROM")||!f[8].equals("FORMAT"))
                    throw new IOException("Expected a tab-separated VCF containing genotypes and a #CHROM header");
                for(int i=9;i<f.length;i++) if(f[i].isBlank()||!header.add(f[i])) throw new IOException("VCF IDs must be unique and nonempty");
                break;
            }
        }
        var sa=roster(a,header);var sb=roster(b,header);
        if (!java.util.Collections.disjoint(sa,sb)) throw new IOException("Object and reference sample lists must be disjoint");
        manifest.put("object_individuals",sa.size());manifest.put("reference_individuals",sb.size());
        manifest.put("vcf_sha256",FollowupSupport.hash(vcf));
        manifest.put("samples_a_sha256",FollowupSupport.hash(a));manifest.put("samples_b_sha256",FollowupSupport.hash(b));
        cmd.addAll(List.of("--format","vcf","--input",vcf.toString(),"--samplesA",a.toString(),"--samplesB",b.toString()));
    }

    private static int alleles(String line,int expected,boolean classic) throws IOException {
        if (line==null) throw new IOException("A genotype matrix ends before the map");
        if (classic && (!line.endsWith(" ")||line.indexOf('\t')>=0))
            throw new IOException("Classic genotype rows require ASCII space separators and a final space before the newline. Check genotype/map row counts");
        String[] f=line.strip().split("\\s+");
        if(f.length<2||f.length%2!=0||expected!=0&&f.length!=expected||classic&&f.length>3000)
            throw new IOException("Diploid genotype rows need a consistent, even number of alleles within each population");
        String missing=classic?"9":"-1";
        for(String val:f) if(!val.equals("0")&&!val.equals("1")&&!val.equals(missing))
            throw new IOException("Text genotypes accept only 0, 1 and the selected provider's missing allele "+missing);
        return f.length;
    }

    private static void finalNewline(Path path) throws IOException {
        try(var bytes=Files.newByteChannel(path)) {
            if(bytes.size()<2) throw new IOException("Empty or truncated classic genotype file");
            bytes.position(bytes.size()-1);
            var last=java.nio.ByteBuffer.allocate(1);
            if(bytes.read(last)!=1||last.get(0)!='\n')
                throw new IOException("End every classic genotype row, including the last, with a space and a newline");
        }
    }

    private record Trio(Path map,Path a,Path b) {}
    private static Trio trio(Map<String,String> o) throws IOException {return new Trio(input(o,"map"),input(o,"pop-a"),input(o,"pop-b"));}
    static long checkText(Path map,Path a,Path b,String chr,boolean classic) throws IOException {
        if(classic){finalNewline(a);finalNewline(b);}
        long markers=0,prev=-1;double genetic=-1;
        int na=0,nb=0;
        try(var ref=classic?Files.newBufferedReader(map):reader(map);var ga=classic?Files.newBufferedReader(a):reader(a);var gb=classic?Files.newBufferedReader(b):reader(b)) {
            for(String line;(line=ref.readLine())!=null;) {
                String[] row=line.strip().split("\\s+");
                if(row.length!=6||!row[1].equals(chr)) throw new IOException("Supply six map fields for one chromosome matching --chr");
                if(classic) for(String token:row) if(token.getBytes(StandardCharsets.UTF_8).length>29)
                    throw new IOException("Classic XP-CLR supports at most 29 bytes per map field; shorten the field");
                int position=Integer.parseInt(row[3]);double distance=Double.parseDouble(row[2]);
                if(position<1||(position<prev || classic&&position==prev)||!Double.isFinite(distance)||distance<0||distance<genetic)
                    throw new IOException("Map rows must be in increasing bp order with nondecreasing finite Morgans");
                prev=position;genetic=distance;markers++;
                if(classic && markers>400000) throw new IOException("Classic XP-CLR supports at most 400,000 markers per scan");
                na=alleles(ga.readLine(),na,classic);nb=alleles(gb.readLine(),nb,classic);
            }
            if(ga.readLine()!=null||gb.readLine()!=null ||markers<2)
                throw new IOException("Map and both genotype matrices need identical variant counts and at least two rows");
        }
        return markers;
    }

    private static void record(Trio t,Map<String,Object> m) throws IOException {
        m.put("map_sha256",FollowupSupport.hash(t.map));m.put("object_genotypes_sha256",FollowupSupport.hash(t.a));
        m.put("reference_genotypes_sha256",FollowupSupport.hash(t.b));
    }

    private static void runProcess(List<String> cmd,Path work,int timeout,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path log=work.resolve("upstream.log");Process p;
        try {p=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Could not start "+cmd.get(0)+". Restore its runtime and shared libraries");}
        try {
            if(!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Upstream scan timed out after "+timeout+" seconds");
        } finally {
            if(p.isAlive()){p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}
        }
        String reason=null;int logErrors=0;
        try(var lines=Files.newBufferedReader(log)) {
            for(String line;(line=lines.readLine())!=null;) {
                if(line.startsWith("STACK ")) manifest.put("runtime_stack_python_numpy_scipy_pandas_scikit_allel_xpclr",line.substring(6));
                if(line.startsWith("MISSING_DEPENDENCY ")||line.contains("error while loading shared libraries"))
                    throw new VariantScoreAnalysis.Unavailable(line+". Install the pinned dependencies for this release");
                if(line.startsWith("--- Logging error ---")) logErrors++;
                if(line.startsWith("AssertionError:")||line.startsWith("ValueError:")||line.startsWith("TypeError:")||
                        line.startsWith("IndexError:")||line.startsWith("RuntimeError:")) reason=line;
            }
        }
        if(p.exitValue()!=0) throw new IOException("Original XP-CLR exited "+p.exitValue()+(reason==null?"":". "+reason));
        if(logErrors>0) warnings.add("The original scanner emitted "+logErrors+" logging error(s) during numerical integration. Review upstream.log and interpret affected likelihoods cautiously.");
    }

    private static double value(String text) {
        if(text.isBlank())return Double.NaN;
        return switch(text.toLowerCase(java.util.Locale.ROOT)){
            case "nan","-nan","+nan"->Double.NaN;
            case "inf","+inf","infinity","+infinity"->Double.POSITIVE_INFINITY;
            case "-inf","-infinity"->Double.NEGATIVE_INFINITY;
            default->Double.parseDouble(text);
        };
    }

    static void checkResult(Path table,boolean classic,Map<String,Object> manifest,List<String> warnings) throws IOException {
        if(!Files.isRegularFile(table)) throw new IOException("Original program did not produce the expected score table");
        int total=0,finite=0,norm=0,emptyClassic=0,estimable=0;
        try(var in=Files.newBufferedReader(table)){
            if(!classic&&!HEADER.equals(in.readLine())) throw new IOException("Unexpected Harding result header");
            for(String line;(line=in.readLine())!=null;){
                String[] f=classic?line.strip().split("\\s+"):line.split("\t",-1);
                if(f.length!=(classic?7:13)) throw new IOException("Incomplete original score row "+(total+1));
                boolean empty=classic && Integer.parseInt(f[2])==0;
                if(empty)emptyClassic++;
                if(Double.isFinite(value(f[classic?5:11]))){finite++;if(!empty)estimable++;}
                if(!classic&&!Double.isFinite(value(f[12])))norm++;
                total++;
            }
        }
        manifest.put("windows",total);manifest.put("finite_raw_scores",finite);
        if(classic){
            manifest.put("zero_snp_grid_points",emptyClassic);manifest.put("finite_nonempty_grid_points",estimable);
            if(emptyClassic==total && total>0) throw new VariantScoreAnalysis.Unavailable("All "+total+" classic grid points have zero SNPs. Their raw numeric values do not support inference. Check the map, SNP coverage and window width in Morgans");
            if(emptyClassic>0)warnings.add(emptyClassic+" original classic grid point(s) contain zero SNPs. Their numeric scores and fitted coefficients are retained verbatim and must be excluded from interpretation.");
            if(estimable==0 && finite>0)throw new VariantScoreAnalysis.Unavailable("No finite classic score has SNP support. Numeric scores at empty grid points cannot be interpreted; check window width and map coverage");
        }
        if(finite==0) throw new VariantScoreAnalysis.Unavailable("No finite XP-CLR windows. Inspect sample counts, polymorphism, window size, SNP minimum and integration diagnostics");
        if(finite<total)warnings.add((total-finite)+" original window(s) have undefined or infinite raw scores. They are retained and must be excluded explicitly from score rankings.");
        if(!classic){manifest.put("undefined_normalized_scores",norm);if(norm>0)warnings.add(norm+" original normalized score(s) are undefined. Inspect missing windows and zero variance in the raw scores.");}
    }

    private static void harding(Map<String,String> o,Path w,Map<String,Object> m,List<String> warnings) throws Exception {
        String version=FollowupSupport.required(o,"runtime-version");var pins=HARDING.get(version);
        if(pins==null)throw new IOException("Choose Harding --runtime-version 1.0.0 or 1.1.2");
        boolean vcf=o.containsKey("vcf"),old=version.equals("1.0.0");
        if(vcf && (o.containsKey("map")||o.containsKey("pop-a")||o.containsKey("pop-b")) ||
                !vcf && (o.containsKey("samples-a")||o.containsKey("samples-b")))
            throw new IOException("Choose the VCF and sample lists, or the text map and population genotype matrices");
        String chr=FollowupSupport.required(o,"chr");
        if(chr.isBlank()||chr.contains(":"))throw new IOException("Supply a single chromosome label");
        int start=integer(o,"start",1,1),size=integer(o,"size",20000,1),step=integer(o,"step",20000,1);
        int max=integer(o,"max-snps",200,2),min=integer(o,"min-snps",10,2);
        double ld=real(o,"ld",0.95,1,false),rate=real(o,"rrate",1e-8,Double.MAX_VALUE,true);
        if(min>max)throw new IOException("--min-snps exceeds --max-snps");
        if(old && (max!=200||min!=10||ld!=0.95||rate!=1e-8))
            throw new IOException("The unmodified Harding 1.0.0 CLI supports only its numeric defaults for SNP counts (10/200), LD (0.95) and rate (1e-8). Its numeric override parser returns strings. Select 1.1.2 for configurable settings");
        if(!vcf&&o.containsKey("rrate"))throw new IOException("Text mode uses the supplied map Morgans. Omit --rrate");
        long seed=Long.parseLong(o.getOrDefault("seed","0"));
        if (seed<0||seed>4294967295L) throw new IOException("Use an unsigned 32-bit NumPy seed");
        Path python=runtime(o,"python");
        if(!o.containsKey("source-dir"))throw new VariantScoreAnalysis.Unavailable("Supply --source-dir for the authenticated original Harding source");
        Path root=Path.of(o.get("source-dir")).toAbsolutePath().normalize();
        for(int i=0;i<MEMBERS.size();i++) if(!FollowupSupport.hash(file(root.resolve(MEMBERS.get(i)))).equals(pins.get(i)))
            throw new VariantScoreAnalysis.Unavailable("Restore the unmodified Harding "+version+" source tree; "+MEMBERS.get(i)+" checksum differs");
        var cmd=new ArrayList<>(List.of(python.toString(),"-I","-B","-c",LAUNCH,root.toString(),Long.toString(seed),version));
        var original=new ArrayList<String>();
        Path prepared=w.resolve("genetic-map.snp");
        try {
            if(vcf)prepareVcf(o,original,m);
            else {
                Trio data=trio(o);
                m.put("markers",checkText(data.map,data.a,data.b,chr,false));record(data,m);
                // Both historical pandas loaders support single spaces. Preserve all six scientific field values.
                try(var in=reader(data.map);var out=Files.newBufferedWriter(prepared)){
                    for(String line;(line=in.readLine())!=null;){out.write(String.join(" ",line.strip().split("\\s+")));out.newLine();}
                }
                original.addAll(List.of("--format","txt","--map",prepared.toString(),"--popA",data.a.toString(),"--popB",data.b.toString()));
            }
            original.addAll(List.of("--chr",chr,"--start",""+start,"--size",""+size,"--step",""+step));
            if(o.containsKey("stop"))original.addAll(List.of("--stop",""+integer(o,"stop",start,start)));
            if(!old){
                original.addAll(List.of("--ld",""+ld,"--maxsnps",""+max,"--minsnps",""+min));
                if(vcf)original.addAll(List.of("--rrate",""+rate));
            }
            if(phased(o))original.add("--phased");
            original.addAll(List.of("--out",w.resolve("scores.tsv").toAbsolutePath().toString()));cmd.addAll(original);
            m.put("runtime_version",version);m.put("seed",seed);m.put("source_sha256_in_entry_init_util_methods_order",pins);
            m.put("original_arguments",original);m.put("provider","hardingnj/xpclr");
            runProcess(cmd,w,integer(o,"timeout-seconds",86400,1),m,warnings);
        } finally {Files.deleteIfExists(prepared);}
        checkResult(w.resolve("scores.tsv"),false,m,warnings);
    }

    private static void alias(Path input,Path target) throws IOException {
        try{Files.createSymbolicLink(target,input);}catch(UnsupportedOperationException|IOException e){Files.copy(input,target);}
    }
    private static void classic(Map<String,String> o,Path w,Map<String,Object> m,List<String> warnings) throws Exception {
        if(!FollowupSupport.required(o,"runtime-version").equals("1.0"))throw new IOException("Use --runtime-version 1.0 for the original Chen executable");
        String chr=FollowupSupport.required(o,"chr");
        if(!chr.matches("[1-9][0-9]*")||Integer.parseInt(chr)<=0)throw new IOException("The classic executable requires a positive integer chromosome and matching map labels");
        Path exe=runtime(o,"executable");
        if(!FollowupSupport.hash(exe).equals(CLASSIC_SHA))throw new VariantScoreAnalysis.Unavailable("Restore the authenticated Reich-distributed Linux XPCLR 1.0 binary");
        Trio data=trio(o);m.put("markers",checkText(data.map,data.a,data.b,chr,true));record(data,m);
        int max=FollowupSupport.integer(o,"max-snps",200,1,10000),grid=integer(o,"grid-bp",2000,1);
        double width=real(o,"window-morgans",0.005,Double.MAX_VALUE,true),ld=real(o,"ld",0.95,1,false);
        var cmd=List.of(exe.toString(),"-xpclr","A.geno","B.geno","map.snp","result","-w1",""+width,""+max,""+grid,chr,phased(o)?"-p1":"-p0",""+ld);
        m.put("original_arguments",cmd.subList(1,cmd.size()));m.put("original_executable_sha256",CLASSIC_SHA);m.put("runtime_version","1.0");
        m.put("provider","Chen, Patterson and Reich classic");m.put("source_initial_rng_state",100);
        Path a=w.resolve("A.geno"),b=w.resolve("B.geno"),map=w.resolve("map.snp");
        try {alias(data.a,a);alias(data.b,b);alias(data.map,map);runProcess(cmd,w,integer(o,"timeout-seconds",86400,1),m,warnings);}
        finally {Files.deleteIfExists(a);Files.deleteIfExists(b);Files.deleteIfExists(map);}
        checkResult(w.resolve("result.xpclr.txt"),true,m,warnings);
    }
}
