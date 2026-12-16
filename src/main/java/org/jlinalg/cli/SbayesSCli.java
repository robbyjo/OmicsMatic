/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R037. GCTB 2.5.5 SBayesS with complete, allele-matched full LD. */
final class SbayesSCli {
    private SbayesSCli() {}
    static final String SHA = "649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346";
    private static final String HELP = """
            sbayess fit --gctb EXE --ldm PREFIX.ldm.full --summary TRAIT.ma --out NEW
              [--chain-length 10000] [--burn-in 2000] [--seed 42] [--timeout 86400]
              Linux x86_64 GCTB 2.5.5. Supply matched .info and .bin plus complete,
              allele-aligned summary statistics. Review parameter estimates, engine.log,
              skeptical SNPs and convergence across seeds before scientific use.
              SKIP3. Restore GCTB or input files. FAIL2. Correct invalid data or execution.
              See docs/gwas-models-family.md for provider hash and limitations.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("fit")) throw new IllegalArgumentException("Use sbayess fit");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("gctb","ldm","summary","chain-length","burn-in","seed","timeout","out"));
            return VariantScoreAnalysis.execute("sbayess","fit",opts,out,err,
                    (dir,m,w) -> fit(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See sbayess --help.");
            return 2;
        }
    }

    private static void require(boolean ok,String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static String[] fields(String line,int count) throws IOException {
        require(line!=null,"Incomplete GCTB table");
        String[] f = line.trim().split("\\s+");
        require(f.length==count,"Expected " + count + " columns in GCTB table");
        return f;
    }

    private static void header(BufferedReader in,String expected) throws IOException {
        String s = in.readLine();
        require(s!=null && s.trim().replaceAll("\\s+"," ").equals(expected),"Expected header " + expected);
    }

    private record Marker(String name,String chr,String bp,String a1,String a2,double freq) {}

    private static List<Marker> reference(Path info,Path bin,Path summary) throws IOException {
        var markers = new ArrayList<Marker>();
        var names = new HashSet<String>();
        int n = 0;
        try (var in = Files.newBufferedReader(info)) {
            header(in,"Chrom ID GenPos PhysPos A1 A2 A1Freq Index WindStart WindEnd WindSize WindWidth N SamplVar LDsum");
            for (String s;(s=in.readLine())!=null;) {
                String[] a = fields(s,15);
                if (markers.isEmpty()) n = positive(a[10],"LD dimension");
                require(names.add(a[1]) && !a[4].equals(a[5]),"Duplicate marker or identical alleles at " + a[1]);
                require(Integer.parseInt(a[7])==markers.size() && Integer.parseInt(a[8])==0
                        && Integer.parseInt(a[9])==n-1 && Integer.parseInt(a[10])==n,"Expected contiguous full LD indexing");
                positive(a[0],"chromosome");
                positive(a[3],"position");
                positive(a[12],"LD sample count");
                for (int k : new int[]{2,11,13,14}) number(a[k],"LD metadata");
                double freq = number(a[6],"A1 frequency");
                require(freq>0 && freq<1,"Expected polymorphic markers");
                markers.add(new Marker(a[1],a[0],a[3],a[4],a[5],freq));
            }
        }
        require(n>1 && n==markers.size() && Files.size(bin)==4L*n*n,"Full LD dimension or binary size mismatch");
        var stats = GctbSparseAudit.readSummary(summary,names);
        require(stats.rows()==n && stats.matched().size()==n,"Provide exactly one GWAS row per LD marker");
        for (Marker v : markers) {
            var a = stats.matched().get(v.name());
            require(v.a1().equals(a.first()) && v.a2().equals(a.second()) && a.frequency()>0 && a.frequency()<1,
                    "Check aligned alleles and A1 frequency for " + v.name());
        }
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(bin)))) {
            for (int i=0;i<n;i++) for (int j=0;j<n;j++) {
                float r = Float.intBitsToFloat(Integer.reverseBytes(in.readInt()));
                require(Math.abs(r)<=1.0001 && (i!=j || Math.abs(r-1)<.0001),"Check full LD values and diagonal");
            }
        }
        return markers;
    }

    static void parameters(Path dir) throws IOException {
        try (var in = Files.newBufferedReader(dir.resolve("fit.parRes"));
             var t = output(dir,"parameters.tsv","parameter","mean","sd")) {
            header(in,"Parameter Mean SD");
            for (String key : List.of("Pi","NnzSnp","SigmaSq","S","GenVar","ResVar","hsq")) {
                String[] row = fields(in.readLine(),3);
                require(key.equals(row[0]),"Missing parameter " + key);
                double value = number(row[1],key), sd = number(row[2],"posterior SD");
                require(sd>=0 && (key.equals("S") || value>=0),"Invalid posterior estimate for " + key);
                if (key.equals("Pi") || key.equals("hsq")) require(value<=1,"Invalid " + key);
                t.printRecord(key,value,sd);
            }
            require(in.readLine()==null,"Unexpected GCTB parameter rows");
        }
    }

    private static void checkSnps(Path dir,List<Marker> markers,List<String> warnings) throws IOException {
        Set<String> flags = new HashSet<>();
        Path file = dir.resolve("fit.skepticalSNPs");
        if (Files.exists(file)) try (var in = Files.newBufferedReader(file)) {
            for (String s;(s=in.readLine())!=null;) {
                String[] a = fields(s,2);
                int i = positive(a[0],"SNP index");
                require(i<=markers.size() && markers.get(i-1).name().equals(a[1]) && flags.add(a[1]),
                        "Unexpected skeptical SNP " + a[1]);
            }
        }
        try (var in = Files.newBufferedReader(dir.resolve("fit.snpRes"))) {
            header(in,"Index Name Chrom Position A1 A2 A1Frq A1Effect SE VarExplained PIP");
            int i = 0;
            for (var v : markers) {
                String[] a = fields(in.readLine(),11);
                require(Integer.parseInt(a[0])==++i && v.name().equals(a[1]) && v.chr().equals(a[2])
                        && v.bp().equals(a[3]) && v.a1().equals(a[4]) && v.a2().equals(a[5]),
                        "GCTB dropped, reordered or changed marker " + v.name());
                double freq = number(a[6],"frequency"), effect = number(a[7],"effect");
                double se = number(a[8],"SE"), variance = number(a[9],"variance"), pip = number(a[10],"PIP");
                require(freq>=0 && freq<=1 && se>=0 && variance>=0 && pip>=0 && pip<=1,"Invalid result for " + v.name());
                if (flags.contains(v.name())) require(effect==0,"Expected zeroed skeptical effect for " + v.name());
            }
            require(in.readLine()==null,"Unexpected GCTB marker rows");
        }
        if (!flags.isEmpty()) warnings.add("WARNING. GCTB zeroed " + flags.size()
                + " skeptical SNP effects for possible poor convergence. Inspect fit.skepticalSNPs, compare independent chains and check LD matching.");
    }

    private static void fit(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warnings) throws Exception {
        int length = positive(opts.getOrDefault("chain-length","10000"),"chain length");
        int burn = positive(opts.getOrDefault("burn-in","2000"),"burn-in");
        int seed = positive(opts.getOrDefault("seed","42"),"seed");
        int timeout = positive(opts.getOrDefault("timeout","86400"),"timeout");
        require((long)length-burn>=2,"Keep at least two post-burn-in iterations");
        Path prefix = Path.of(FollowupSupport.required(opts,"ldm")).toAbsolutePath().normalize();
        require(prefix.toString().endsWith(".ldm.full"),"Use a GCTB .ldm.full prefix");
        Pin exe = input(opts,"gctb");
        require(exe.sha256().equals(SHA),"Expected official GCTB 2.5.5 Linux executable SHA-256 " + SHA);
        if (!System.getProperty("os.name").equals("Linux") || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch"))
                || !Files.isExecutable(exe.path()))
            throw new VariantScoreAnalysis.Unavailable("Use GCTB 2.5.5 with execute permission on Linux x86_64");
        Pin info = Pin.read(Path.of(prefix+".info")), bin = Pin.read(Path.of(prefix+".bin")), summary = input(opts,"summary");
        List<Marker> markers = reference(info.path(),bin.path(),summary.path());
        m.put("gctb_sha256",exe.sha256());
        m.put("ld_info_sha256",info.sha256());
        m.put("ld_binary_sha256",bin.sha256());
        m.put("summary_sha256",summary.sha256());
        m.put("markers",markers.size());
        m.put("chain_length",length);
        m.put("burn_in",burn);
        m.put("seed",seed);
        var cmd = List.of(exe.path().toString(),"--sbayes","S","--ldm",prefix.toString(),
                "--gwas-summary",summary.path().toString(),"--chain-length",""+length,
                "--burn-in",""+burn,"--seed",""+seed,"--out","fit");
        Path log = dir.resolve("engine.log");
        int rc = process(cmd,log,dir,timeout);
        for (var p : List.of(exe,info,bin,summary)) p.check();
        if (rc!=0 || !Files.isRegularFile(dir.resolve("fit.parRes")) || !Files.isRegularFile(dir.resolve("fit.snpRes")))
            throw new IOException("GCTB exit " + rc + " or incomplete products. Check summary and LD compatibility. " + diagnostic(log));
        parameters(dir);
        checkSnps(dir,markers,warnings);
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(s -> s.toLowerCase(Locale.ROOT).contains("warning")))
                warnings.add("WARNING. Review GCTB warnings in engine.log before using any estimates.");
        }
        warnings.add("WARNING. One chain cannot establish convergence. Repeat with independent seeds and review LD and allele matching.");
    }
}
