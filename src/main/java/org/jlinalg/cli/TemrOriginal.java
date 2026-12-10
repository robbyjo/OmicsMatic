/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Adapter for the original source-identified TEMR R package. */
final class TemrOriginal {
    static final String COMMIT="6566f33527c6e575aaced2840518c1a11aaa2957";
    static final String ARCHIVE="62d3dd0154bfadc6ef4401ff08204d9c2db021aedb4adcdda603f949562fdea1";
    private static final List<String> IDENTITY=List.of("DESCRIPTION","NAMESPACE","R/TEMR","R/TEMR.rdb","R/TEMR.rdx",
            "Meta/package.rds","Meta/nsInfo.rds");
    private static final String SETUP="Run tools/literature/temr/install_original.py --library NEW_DIR, then supply --library DIR or TEMR_R_LIBRARY. See docs/literature/temr/ORIGINAL.md";
    private static final Set<String> METHODS=Set.of("CG","BFGS","Nelder-Mead","L-BFGS-B","SANN","Brent");
    private static final String HELP="""
            temr fit-original --instruments FILE --populations T1,T2,A --out NEW
              [--rho FILE --rho-decimals N] [--method CG|BFGS|Nelder-Mead|L-BFGS-B|SANN|Brent] [--seed N]
              [--library DIR] [--rscript PATH] [--timeout-seconds N]
              Use harmonized summary effects and standard errors in all populations. The last population is auxiliary.
              The original package estimates rho when omitted. The default optimizer is CG; SANN uses seed 177 unless set.
              See docs/literature/temr/ORIGINAL.md for private setup, optimizer failures and scientific warnings.
            """;
    private TemrOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (!"fit-original".equals(op)) { err.println("FAIL2. Unknown original TEMR operation "+op);return 2; }
        if (args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("instruments","populations","rho","rho-decimals","method","seed","out",
                    "rscript","library","timeout-seconds"));
            return VariantScoreAnalysis.execute("temr",op,opts,out,err,
                    (dir,manifest,warnings)->analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". Use temr fit-original --help.");return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String method=opts.getOrDefault("method","CG");
        if (!METHODS.contains(method)) throw new IOException("Unsupported original optimizer "+method);
        String seed=(opts.containsKey("seed") || "SANN".equals(method))
                ? Integer.toString(FollowupSupport.integer(opts,"seed",177,0,Integer.MAX_VALUE)) : "none";
        String supplied=opts.getOrDefault("library",System.getenv("TEMR_R_LIBRARY"));
        if (supplied==null || supplied.isBlank()) throw new VariantScoreAnalysis.Unavailable(SETUP);
        Path library=Path.of(supplied).toAbsolutePath().normalize();
        Map<String,String> identity=identify(library);
        Path inputs=Path.of(FollowupSupport.required(opts,"instruments")).toAbsolutePath().normalize();
        Path rho=opts.containsKey("rho")?Path.of(opts.get("rho")).toAbsolutePath().normalize():null;
        String inputHash=FollowupSupport.hash(inputs);
        String rhoHash=rho==null?null:FollowupSupport.hash(rho);
        int decimals=opts.containsKey("rho-decimals")?FollowupSupport.integer(opts,"rho-decimals",9,0,15):-1;
        if (decimals>=0 && rho==null) throw new IOException("--rho-decimals requires a supplied rho matrix");
        TemrData data=TemrData.read(inputs,FollowupSupport.required(opts,"populations"),rho,decimals);
        if (decimals>=0) {
            manifest.put("supplied_rho_decimal_places",decimals);
            double minimum=data.minRhoEigenvalue();
            manifest.put("supplied_rho_minimum_eigenvalue",minimum);
            if (minimum<=TemrData.roundingBound(data.populations().size(),decimals))
                warnings.add("The supplied rho matrix is singular or its smallest eigenvalue is within the declared rounding precision. "
                        +"Original TEMR receives the supplied entries unchanged. Review conditional variance, effect estimates and p-values before use.");
        }
        manifest.put("temr_source_commit",COMMIT);manifest.put("temr_source_archive_sha256",ARCHIVE);
        manifest.put("installed_package_sha256",identity);
        manifest.put("instruments_sha256",inputHash);
        manifest.put("populations",data.populations());manifest.put("auxiliary",data.populations().get(data.populations().size()-1));
        manifest.put("instruments",data.snps().size());manifest.put("rho_source",rho==null?"estimated by original TEMR":"supplied");
        if (rho!=null) manifest.put("rho_sha256",rhoHash);
        manifest.put("method",method);manifest.put("seed",seed);
        Path work=Files.createTempDirectory(dir,".temr-");
        try {
            Path worker=work.resolve("original.R");
            try(var resource=TemrOriginal.class.getResourceAsStream("/org/jlinalg/cli/temr/original.R")) {
                if (resource==null) throw new IOException("Packaged TEMR R adapter is missing");
                Files.copy(resource,worker);
            }
            data.writeMatrices(work);
            String r=opts.containsKey("rscript")?opts.get("rscript"):System.getenv("TEMR_RSCRIPT");
            if (r==null || r.isBlank()) r="Rscript";
            if (r.contains("/") || r.contains("\\")) r=Path.of(r).toAbsolutePath().normalize().toString();
            Path log=dir.resolve("original.log");
            ProcessBuilder pb=new ProcessBuilder(r,"--vanilla",worker.toString(),library.toString(),work.toString(),
                    dir.toAbsolutePath().toString(),method,seed).directory(dir.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile());
            int seconds=FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
            Process proc;
            try { proc=pb.start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Rscript could not start. Supply --rscript or TEMR_RSCRIPT. "+SETUP); }
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("Original TEMR exceeded --timeout-seconds="+seconds);
            } finally {
                if (proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly(); }
            }
            Path notes=dir.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(notes)) {
                try(var lines=Files.lines(notes)) { lines.limit(20).forEach(s->warnings.add("Original TEMR: "+s)); }
            }
            if (proc.exitValue()!=0) {
                String msg;
                try(var lines=Files.lines(log,StandardCharsets.UTF_8)) { msg=String.join(" ",lines.limit(12).toList()); }
                if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(msg+" "+SETUP);
                throw new IOException("Original TEMR failed using "+method+" (exit "+proc.exitValue()+"). "+msg
                        +". Check instrument count, exposure variation, rho and optimizer; Brent requires bounds unavailable in this release");
            }
            if (!identity.equals(identify(library)) || !inputHash.equals(FollowupSupport.hash(inputs))
                    || (rho!=null && !rhoHash.equals(FollowupSupport.hash(rho)))) throw new IOException("An original TEMR input or runtime changed");
            int targets=data.populations().size()-1;
            long invalid=inspect(dir.resolve("temr.tsv"),"population\tbeta\tstat\tp_value",targets,1)
                    +inspect(dir.resolve("population-estimates.tsv"),"population\tmethod\tbeta\tse\tstatistic\tp_value",
                    data.populations().size()*3,2);
            if (!Files.isRegularFile(dir.resolve("original.rds")) || Files.size(dir.resolve("original.rds"))==0)
                throw new IOException("The original result object is missing");
            manifest.put("temr_target_rows",targets);manifest.put("nonfinite_returned_fields",invalid);
            if (invalid>0) warnings.add("Original TEMR returned "+invalid+" nonfinite numeric fields. Inspect the estimates and original.rds before interpretation.");
            try (var result=Files.lines(dir.resolve("temr.tsv"))) {
                long positive=result.skip(1).map(line->line.split("\t",-1)[2])
                        .filter(s->!Set.of("NA","NaN","Inf","-Inf").contains(s))
                        .mapToDouble(Double::parseDouble).filter(v->v>0).count();
                manifest.put("positive_original_signed_statistics",positive);
                if (positive>0) warnings.add("The original fit returned a positive signed likelihood statistic for "+positive
                        +" target(s), indicating a fitted value worse than its null fit. Inspect the optimizer and supplied rho.");
            }
            try (var result=Files.lines(dir.resolve("temr.tsv"))) {
                long zero=result.skip(1).map(line->line.split("\t",-1)[3]).filter(s->s.equals("0") || s.equals("-0")).count();
                manifest.put("returned_zero_target_pvalues",zero);
                if (zero>0) warnings.add("Original TEMR returned p=0 for "+zero+" target(s) at R double precision. "
                        +"Report these as below numeric resolution and retain their signed likelihood statistics.");
            }
            if (method.equals("SANN")) warnings.add("SANN is stochastic. Report seed "+seed+" and examine stability across seeds.");
        } finally { FollowupSupport.removeTree(work); }
    }

    static Map<String,String> identify(Path library) throws IOException {
        Path receipt=library.resolve("TEMR-source.properties");
        if (!Files.isRegularFile(receipt)) throw new VariantScoreAnalysis.Unavailable("Private TEMR source receipt unavailable. "+SETUP);
        Properties p=new Properties();
        try(var in=Files.newInputStream(receipt)) { p.load(in); }
        if (!COMMIT.equals(p.getProperty("source_commit")) || !ARCHIVE.equals(p.getProperty("archive_sha256"))
                || !"0.1.0".equals(p.getProperty("version"))) throw new VariantScoreAnalysis.Unavailable("Unrecognized TEMR source receipt. "+SETUP);
        Map<String,String> hashes=new LinkedHashMap<>();
        for (String key:IDENTITY) {
            Path f=library.resolve("TEMR").resolve(key);
            if (!Files.isRegularFile(f) || !Objects.equals(FollowupSupport.hash(f),p.getProperty(key)))
                throw new VariantScoreAnalysis.Unavailable("TEMR package identity differs at "+key+". "+SETUP);
            hashes.put(key,p.getProperty(key));
        }
        return hashes;
    }

    static long inspect(Path file,String header,int expected,int firstNumeric) throws IOException {
        int rows=0;long nonfinite=0;
        int width=header.split("\t",-1).length;
        try (var reader=Files.newBufferedReader(file)) {
            if (!header.equals(reader.readLine())) throw new IOException("Unexpected original table header: "+file.getFileName());
            for(String row; (row=reader.readLine())!=null;) {
                String[] fields=row.split("\t",-1);
                if (fields.length!=width) throw new IOException("Incomplete original table row: "+file.getFileName());
                rows++;
                for (int i=firstNumeric;i<width;i++) {
                    if (Set.of("NA","NaN","Inf","-Inf").contains(fields[i])) nonfinite++;
                    else if (!Double.isFinite(Double.parseDouble(fields[i]))) nonfinite++;
                }
            }
        }
        if (rows!=expected) throw new IOException("Original table returned "+rows+" rows; expected "+expected);
        return nonfinite;
    }
}
