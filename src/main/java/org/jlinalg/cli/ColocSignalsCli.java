/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

import static org.jlinalg.cli.ColocSignalPlan.*;
import static org.jlinalg.cli.ColocSignalResults.*;

/** Batch original or native coloc inference followed by shared posterior decisions. */
public final class ColocSignalsCli {
    private ColocSignalsCli() {}

    private static final String INSTALL =
        "Install R with coloc 5.2.3 or 6.0.3 and susieR 0.14.2 in a permitted library. "
        + "Set --rscript to its Rscript executable and R_LIBS_USER to the library. "
        + "If unavailable, skip this analysis.";
    private static final String HELP = """
        coloc-signals --method susie|abf --traits traits.tsv --pairs pairs.tsv --out NEW_DIRECTORY
          --engine r|native    R is the default. Native Java runs both abf and susie.
          --rscript Rscript    Use the installed coloc and susieR packages for the R engine.
          --p1 1e-4 --p2 1e-4 --p12 P   Shared prior defaults to 5e-6 for susie and 1e-5 for abf.
          --h4 0.8 --odds 0    Require H4 > cutoff. Positive odds also require H4/H3 > odds.
          --h4-rule gt|ge      Default gt. Use ge for inclusive H4 thresholds as in R053.
          --coverage 0.95      Conditional SNP set and SuSiE coverage.
          --prior-mode checked|exclusive   Default checked. For exclusive per-SNP hypotheses
            supply all three priors explicitly, with sum < 1 (susie only). See the guide.
          --effects 5 --purity 0.5 --overlap 0.5 --iterations 100 (susie only)
          --timeout 3600       R process limit in seconds.
        Trait columns: trait type n sdY s stats ld. Use NA for unused fields. Paths relative to traits.
        Pair columns: comparison group trait1 trait2. Use literal tabs. Stats: SNP beta varbeta,
        or SNP pvalues MAF for abf. LD needs signed correlations in the same order and effect coding.
        Read WARNINGS.md and comparisons.tsv first. Only complete groups have maxima.
        Exit 3 missing prerequisite, exit 2 failure, exit 0 completed (may include NO_RESULT).
        See docs/literature/coloc-signals.md and docs/literature/coloc-susie.md.
        """;

    record Options(String method, String rscript, Path traits, Path pairs, double p1, double p2,
                   double p12, double h4, double odds, double coverage, double purity, double overlap,
                   int effects, int iterations, int timeout, String engine, String h4Rule, String priorMode) {
        static Options parse(Map<String,String> values) {
            String method = required(values, "--method");
            if (!Set.of("susie","abf").contains(method)) throw new IllegalArgumentException("Choose susie or abf");
            boolean multi = method.equals("susie");
            String engine=values.getOrDefault("--engine","r");
            if (!Set.of("native","r").contains(engine)) throw new IllegalArgumentException("Choose --engine r or native");
            if (engine.equals("native") && (values.containsKey("--rscript") || values.containsKey("--timeout")))
                throw new IllegalArgumentException("Omit --rscript and --timeout with --engine native");
            for (var flag : values.keySet()) {
                if (Set.of("--method","--engine","--rscript","--traits","--pairs","--out","--p1","--p2","--p12",
                        "--h4","--odds","--coverage","--timeout","--h4-rule","--prior-mode").contains(flag)) continue;
                if (!multi || !Set.of("--effects","--purity","--overlap","--iterations").contains(flag))
                    throw new IllegalArgumentException("Unknown or inapplicable option " + flag);
            }
            String r = values.getOrDefault("--rscript","Rscript");
            if (Path.of(r).getParent()!=null) r = Path.of(r).toAbsolutePath().normalize().toString();
            double a = number(values,"--p1",1e-4), b = number(values,"--p2",1e-4);
            double both = number(values,"--p12",multi?5e-6:1e-5);
            String mode = values.getOrDefault("--prior-mode","checked");
            if (mode.equals("exclusive")) {
                if (!multi || !values.keySet().containsAll(Set.of("--p1","--p2","--p12"))
                        || !(a>0 && b>0 && both>0 && a+b+both<1))
                    throw new IllegalArgumentException("Exclusive SuSiE requires explicit positive p1, p2, p12 with sum below one");
            } else if (!mode.equals("checked")) {
                throw new IllegalArgumentException("Choose --prior-mode checked or exclusive");
            } else if (!(both>0 && both<=Math.min(a,b) && a<1 && b<1))
                throw new IllegalArgumentException("Require 0 < p12 <= min(p1,p2) and both marginal priors < 1");
            double cover = fraction(values,"--coverage",0.95);
            if (cover==0 || cover==1) throw new IllegalArgumentException("Coverage must be between 0 and 1 exclusively");
            String rule = values.getOrDefault("--h4-rule","gt");
            if (!Set.of("gt","ge").contains(rule)) throw new IllegalArgumentException("Choose --h4-rule gt or ge");
            if (multi && engine.equals("native") && (integer(values,"--effects",5)>5000
                    || integer(values,"--iterations",100)>100000))
                throw new IllegalArgumentException("Native SuSiE accepts up to 5000 effects and 100000 iterations");
            return new Options(method,r,Path.of(required(values,"--traits")),Path.of(required(values,"--pairs")),
                a,b,both,fraction(values,"--h4",0.8),number(values,"--odds",0),cover,
                fraction(values,"--purity",0.5),fraction(values,"--overlap",0.5),
                integer(values,"--effects",5),integer(values,"--iterations",100),integer(values,"--timeout",3600),engine,rule,mode);
        }

        private static int integer(Map<String,String> m, String k, int fallback) {
            int n = Integer.parseInt(m.getOrDefault(k,Integer.toString(fallback)));
            if (n<1) throw new IllegalArgumentException(k+" must be positive");
            return n;
        }
        private static double number(Map<String,String> m, String k, double fallback) {
            double n = Double.parseDouble(m.getOrDefault(k,Double.toString(fallback)));
            if (!Double.isFinite(n) || n<0) throw new IllegalArgumentException(k+" must be nonnegative and finite");
            return n;
        }
        private static double fraction(Map<String,String> m, String k, double fallback) {
            double n = number(m,k,fallback);
            if (n>1) throw new IllegalArgumentException(k+" must be at most one");
            return n;
        }
        void write(Path to) throws IOException {
            if (engine.equals("native") && method.equals("susie")) {
                Files.writeString(to,"method\tengine\teffects\tcoverage\tpurity\titerations\toverlap\tp1\tp2\tp12\th4\todds\th4_rule\tprior_mode\n"
                        + row(method,engine,effects,coverage,purity,iterations,overlap,p1,p2,p12,h4,odds,h4Rule,priorMode));
                return;
            }
            if (engine.equals("native")) {
                Files.writeString(to,"method\tengine\tcoverage\tp1\tp2\tp12\th4\todds\th4_rule\n"+
                        row(method,engine,coverage,p1,p2,p12,h4,odds,h4Rule));
                return;
            }
            Files.writeString(to, "method\teffects\tcoverage\tpurity\titerations\toverlap\tp1\tp2\tp12\th4\todds\ttimeout\th4_rule\tprior_mode\n"
                + row(method,effects,coverage,purity,iterations,overlap,p1,p2,p12,h4,odds,timeout,h4Rule,priorMode));
        }
    }

    private static String required(Map<String,String> m,String flag) {
        if (!m.containsKey(flag)) throw new IllegalArgumentException("Missing "+flag);
        return m.get(flag);
    }
    static String row(Object... columns) {
        var s = new StringJoiner("\t","","\n");
        for (Object x:columns) s.add(String.valueOf(x));
        return s.toString();
    }
    static String clean(String s) { return String.valueOf(s).replaceAll("[\\r\\n\\t]+"," "); }
    static String message(Throwable e) { return clean(e.getMessage()==null?e.toString():e.getMessage()); }

    public static void main(String[] args) {
        int code = run(args,System.out,System.err);
        if (code!=0) System.exit(code);
    }
    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length > 0 && args[0].equals("mspa"))
            return ColocMspa.run(Arrays.stream(args).skip(1)
                    .filter(s->!s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new),out,err);
        if (args.length > 0 && args[0].equals("reported"))
            return ColocReported.run(Arrays.stream(args).skip(1)
                    .filter(s->!s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new),out,err);
        if (args.length > 0 && args[0].equals("intervals"))
            return ColocIntervalsCli.run(Arrays.stream(args).skip(1)
                    .filter(s->!s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new),out,err);
        if (args.length > 0 && args[0].equals("sensitivity"))
            return ColocPriorCli.run(Arrays.stream(args).skip(1)
                    .filter(s->!s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new),out,err);
        if (args.length > 0 && args[0].equals("groups"))
            return ColocGroups.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length==1 && args[0].equals("--help")) { out.print(HELP); out.print(ColocGroups.HELP); out.print(ColocPriorCli.HELP); out.print(ColocIntervalsCli.HELP); out.print(ColocReported.HELP); out.print(ColocMspa.HELP); return 0; }
        Path dir = null;
        try {
            var flags = new LinkedHashMap<String,String>();
            for(int i=0;i<args.length;i++) {
                String name=args[i];
                if (name.equals("--no-config") || name.equals("--no-log")) continue;
                if (!name.startsWith("--") || ++i>=args.length || args[i].isBlank() || args[i].startsWith("--")
                    || flags.putIfAbsent(name,args[i])!=null)
                    throw new IllegalArgumentException("Check duplicate or missing argument for "+name);
            }
            Path path=Path.of(required(flags,"--out")).toAbsolutePath().normalize();
            Files.createDirectories(path.getParent());
            dir=Files.createDirectory(path);
            Options options=Options.parse(flags);
            var scratch=Files.createTempDirectory("coloc-signals-");
            try {
                return execute(options,dir,scratch,out,err);
            } finally {
                try {
                    try (var files=Files.list(scratch)) {
                        for(var f:files.toList()) Files.delete(f);
                    }
                    Files.delete(scratch);
                } catch (IOException e) {
                    err.println("WARNING: check permissions and remove temporary files from "+scratch);
                }
            }
        } catch (Exception e) {
            if (e instanceof InterruptedException) Thread.currentThread().interrupt();
            return stop(dir,2,"Check options and inputs. Choose a fresh output directory. "+message(e),err);
        }
    }

    private static MessageDigest sha() {
        try { return MessageDigest.getInstance("SHA-256"); }
        catch(NoSuchAlgorithmException e) { throw new AssertionError(e); }
    }

    static String hash(Path f) throws IOException {
        var digest=sha();
        try (var input=new DigestInputStream(Files.newInputStream(f),digest)) {
            input.transferTo(OutputStream.nullOutputStream());
        }
        return HexFormat.of().formatHex(digest.digest());
    }

    private static String snapshot(Path p, Path tmp, Map<Path,String> copied, StringBuilder manifest)
            throws IOException {
        if (copied.containsKey(p)) return copied.get(p);
        String name="input"+copied.size()+".tsv";
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new NoSuchFileException(p.toString());
        Path copy=tmp.resolve(name);
        try (var src=Files.newInputStream(p);
             var data=p.toString().endsWith(".gz") ? new GZIPInputStream(src) : src;
             var sink=Files.newOutputStream(copy)) {
            data.transferTo(sink);
        }
        manifest.append(row(name,hash(copy),clean(p.toString())));
        copied.put(p,name);
        return name;
    }

    private static int execute(Options cfg, Path dir, Path tmp, PrintStream out, PrintStream err)
            throws IOException, InterruptedException {
        List<Job> jobs;
        StringBuilder manifest=new StringBuilder("file\tsha256_uncompressed\tpath\n");
        try {
            var h1=hash(cfg.traits());
            var h2=hash(cfg.pairs());
            jobs=read(cfg.traits(),cfg.pairs(),cfg.method());
            if (!h1.equals(hash(cfg.traits())) || !h2.equals(hash(cfg.pairs())))
                throw new IOException("The manifests changed while being read");
            manifest.append(row("traits",h1,clean(cfg.traits().toString())));
            manifest.append(row("pairs",h2,clean(cfg.pairs().toString())));
        } catch (NoSuchFileException | AccessDeniedException e) {
            return stop(dir,3,"Restore the missing or unreadable input manifest "+message(e),err);
        }
        var traits=new LinkedHashSet<Trait>();
        for (Job j:jobs) { traits.add(j.first()); traits.add(j.second()); }
        var inputs=new StringBuilder("trait\ttype\tn\tsdY\ts\tstats\tld\n");
        var copied=new HashMap<Path,String>();
        var unavailable=new HashMap<Trait,Status>();
        for (Trait t:traits) {
            try {
                String stats=snapshot(t.stats(),tmp,copied,manifest);
                String ld=t.ld()==null?"NA":snapshot(t.ld(),tmp,copied,manifest);
                inputs.append(row(t.id(),t.type(),t.n(),Double.isNaN(t.sdY())?"NA":t.sdY(),
                                  Double.isNaN(t.s())?"NA":t.s(),stats,ld));
            } catch (NoSuchFileException | AccessDeniedException e) {
                unavailable.put(t,new Status("SKIP3","Restore "+t.id()+" input "+message(e)));
            } catch (IOException e) {
                unavailable.put(t,new Status("FAIL2","Check "+t.id()+" input "+message(e)));
            }
        }
        var skipped=new HashMap<String,Status>();
        var plan=new StringBuilder("comparison\tgroup\ttrait1\ttrait2\n");
        for (Job j:jobs) {
            Status a=unavailable.get(j.first()), b=unavailable.get(j.second());
            if (a==null && b==null) plan.append(row(j.comparison(),j.group(),j.first().id(),j.second().id()));
            else if (a==null || b==null) skipped.put(j.comparison(),a==null?b:a);
            else skipped.put(j.comparison(),new Status(a.code().equals("FAIL2")?a.code():b.code(),
                                                       a.detail()+" and "+b.detail()));
        }
        cfg.write(tmp.resolve("options.tsv"));
        Files.copy(tmp.resolve("options.tsv"),dir.resolve("options.tsv"));
        Files.writeString(dir.resolve("inputs.tsv"),manifest);
        Files.writeString(dir.resolve("traits.tsv"),inputs);
        if (cfg.engine().equals("native")) {
            if (cfg.method().equals("susie"))
                ColocSignalSusie.run(cfg,jobs,skipped.keySet(),copied,tmp,dir);
            else ColocSignalNative.run(cfg,jobs,skipped.keySet(),copied,tmp,dir);
        } else if (skipped.size()<jobs.size()) {
            Files.writeString(tmp.resolve("traits.tsv"),inputs);
            Files.writeString(tmp.resolve("jobs.tsv"),plan);
            Files.writeString(tmp.resolve("engine.R"),ColocSignalEngine.SCRIPT);
            Process proc;
            try {
                proc=new ProcessBuilder(cfg.rscript(),"--vanilla","engine.R").directory(tmp.toFile())
                        .redirectErrorStream(true).redirectOutput(dir.resolve("R.log").toFile()).start();
            } catch (IOException e) {
                return stop(dir,3,INSTALL+" "+message(e),err);
            }
            try {
                if (!proc.waitFor(cfg.timeout(),TimeUnit.SECONDS))
                    return stop(dir,2,"R timed out. Inspect R.log and input size or raise --timeout.",err);
            } finally {
                if (proc.isAlive()) { proc.destroyForcibly(); proc.waitFor(); }
            }
            if(Files.isRegularFile(tmp.resolve("runtime.tsv")))
                Files.copy(tmp.resolve("runtime.tsv"),dir.resolve("runtime.tsv"));
            if(proc.exitValue()==3) return stop(dir,3,INSTALL+" See R.log.",err);
            if(proc.exitValue()!=0) return stop(dir,2,"R failed. Check R.log, the model, and LD inputs.",err);
            if(!Files.isRegularFile(dir.resolve("runtime.tsv"))) throw new IOException("No R runtime record");
        }
        return publish(jobs,skipped,cfg,tmp,dir,out,err);
    }
}
