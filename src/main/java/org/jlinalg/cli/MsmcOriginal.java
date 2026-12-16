/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Run separately identified genuine MSMC editions on precomputed multihetsep inputs. */
final class MsmcOriginal {
    private MsmcOriginal() {}
    static final String CLASSIC = "msmc-0.1.0", SECOND = "msmc2-2.1.2";
    static final Map<String,String> BINARIES = Map.of(
            CLASSIC,"92d4efd5a9f48945298e0a341225e6dd7683908069c7ff26c57d12f11bccfb95",
            SECOND,"517f089162ad8763321bd8bf7e6276ba79fdd4d09be3fde7d5e161dab24da70d");
    private static final Set<String> FLAGS = Set.of("fixed-recombination","skip-ambiguous","quantile-boundaries");
    private static final Set<String> OPTIONS = Set.of("edition","executable","input-list","out","iterations","threads",
            "segments","rho-over-mu","fixed-recombination","indices","subpop-labels","skip-ambiguous","quantile-boundaries","timeout-seconds","runtime-sha256","build-receipt");
    private static final Pattern SEGMENTS = Pattern.compile("[1-9][0-9]*\\*[1-9][0-9]*(\\+[1-9][0-9]*\\*[1-9][0-9]*)*");
    private static final Pattern ALLELES = Pattern.compile("[ACGT01N?]+");
    static final String HELP = """
            msmc infer-original --edition msmc-0.1.0|msmc2-2.1.2 --executable ORIGINAL_BINARY
                                --input-list CONTIGS.txt --out NEW_DIRECTORY
                [--iterations N] [--threads N] [--segments '3*2+2*1'] [--rho-over-mu R]
                [--fixed-recombination] [--indices 0,1,2,3] [--skip-ambiguous] [--timeout-seconds N]
            List one plain four-column multihetsep file per line, relative to the list or absolute.
            Classical MSMC supports --subpop-labels 0,0,1,1. MSMC2 also supports --indices 0-2,0-3,1-2,1-3
            and --quantile-boundaries. Indices are zero based. Unspecified inference settings use original defaults.
            Runtime hashes identify the tested releases. The official MSMC2 v2.1.2 binary prints version 2.1.1.
            For another source-verified classical build, pass --runtime-sha256 HASH --build-receipt PROVENANCE.json.
            Read inference.final.txt, inference.loop.txt, inference.log and WARNINGS.md when present.
            For scaling fitted rates see msmc trajectory --help. See docs/literature/msmc/ORIGINAL.md for installation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("msmc infer-original   Fit original MSMC or MSMC2 to multihetsep inputs.");
            out.println("msmc trajectory       Scale fitted coalescence rates and combine within/cross runs.");
            out.println("msmc replicates       Summarize fitted trajectories, standard errors and replicate threshold ages.");
            return 0;
        }
        if (args[0].equals("trajectory")) return MsmcTrajectory.run(args,out,err);
        if (args[0].equals("replicates")) return MsmcReplicates.run(args,out,err);
        if (!args[0].equals("infer-original")) {
            err.println("FAIL2. Unknown subcommand. See msmc --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var expanded = new ArrayList<String>();
            for (String arg : Arrays.copyOfRange(args,1,args.length)) {
                expanded.add(arg);
                if (arg.startsWith("--") && FLAGS.contains(arg.substring(2))) expanded.add("true");
            }
            var opts = FollowupSupport.options(expanded.toArray(String[]::new), OPTIONS);
            return VariantScoreAnalysis.execute("MSMC","infer-original",opts,out,err,
                    (work,manifest,warnings)->infer(work,opts,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See msmc infer-original --help.");
            return 2;
        }
    }

    static List<String> arguments(String edition, Map<String,String> opts, int width) throws IOException {
        if (!BINARIES.containsKey(edition)) throw new IOException("Choose msmc-0.1.0 or msmc2-2.1.2");
        var args = new ArrayList<String>();
        for (String name : List.of("iterations","threads")) {
            if (opts.containsKey(name)) {
                int value = FollowupSupport.integer(opts,name,1,1,Integer.MAX_VALUE);
                args.add(name.equals("threads") ? "-t" : "-i"); args.add(Integer.toString(value));
            }
        }
        if (opts.containsKey("segments")) {
            String value=opts.get("segments");
            if (!SEGMENTS.matcher(value).matches()) throw new IOException("Use positive repetition*group-size terms for --segments");
            args.add("-p"); args.add(value);
        }
        if (opts.containsKey("rho-over-mu")) {
            double value=FollowupSupport.number(opts,"rho-over-mu",.25);
            if (!Double.isFinite(value) || value<=0) throw new IOException("Use a positive finite --rho-over-mu");
            args.add("-r"); args.add(opts.get("rho-over-mu"));
        }
        boolean classic=edition.equals(CLASSIC);
        int selected = width;
        if (opts.containsKey("indices")) {
            String selection=opts.get("indices");
            boolean pairs=selection.contains("-");
            if (classic && pairs) throw new IOException("Classical MSMC accepts a comma-separated list of haplotype indices");
            var distinct=new HashSet<String>();
            for (String part:selection.split(",",-1)) {
                if (!part.matches(pairs ? "[0-9]+-[0-9]+" : "[0-9]+")) throw new IOException("Check the zero-based --indices list");
                String[] ends=part.split("-");
                int a=index(ends[0],width);
                int b=pairs ? index(ends[1],width) : a;
                if (pairs && a==b) throw new IOException("A pair must contain two distinct haplotypes");
                String key=Math.min(a,b)+":"+Math.max(a,b);
                if (!distinct.add(key)) throw new IOException("Use distinct haplotypes or unordered pairs for --indices");
            }
            if (!pairs && distinct.size()<2) throw new IOException("Select at least two haplotypes");
            selected=distinct.size(); args.add("-I");args.add(selection);
        }
        if (opts.containsKey("subpop-labels")) {
            String labels=opts.get("subpop-labels");
            if (!classic || !labels.matches("[01](,[01])*") || labels.split(",").length!=selected)
                throw new IOException("Classical --subpop-labels requires one 0 or 1 per selected haplotype");
            args.add("-P");args.add(labels);
        }
        if (opts.containsKey("fixed-recombination")) args.add(classic ? "-R" : "--fixedRecombination");
        if (opts.containsKey("skip-ambiguous")) args.add("-s");
        if (opts.containsKey("quantile-boundaries")) {
            if (classic) throw new IOException("--quantile-boundaries is an MSMC2 option");
            args.add("--quantileBoundaries");
        }
        return args;
    }

    private static int index(String value,int width) throws IOException {
        int i=Integer.parseInt(value);
        if (i>=width) throw new IOException("Haplotype index "+i+" is outside the "+width+" input haplotypes");
        return i;
    }

    record Input(int width,long rows,long missingRows,long ambiguousRows) {}
    static Input check(Path path) throws IOException {
        int width=0;long rows=0,previous=0,missingRows=0,ambiguousRows=0;String contig=null;
        try (var stream=Files.newBufferedReader(path)) {
            for (String line;(line=stream.readLine())!=null;) {
                rows++;
                String[] fields=line.strip().split("\\s+");
                if (fields.length!=4) throw new IOException("Expected four multihetsep columns at "+path+" line "+rows);
                if (contig==null) contig=fields[0];
                if (!fields[0].equals(contig)) throw new IOException("Split different contigs into separate multihetsep files");
                long pos=Long.parseLong(fields[1]), called=Long.parseLong(fields[2]);
                if (pos<=previous || called<1 || called>pos-previous)
                    throw new IOException("Check increasing position and positive callable-base count at "+path+" line "+rows);
                previous=pos;
                if (fields[3].indexOf(',')>=0) ambiguousRows++;
                if (fields[3].indexOf('N')>=0 || fields[3].indexOf('?')>=0) missingRows++;
                for (String phase:fields[3].split(",",-1)) {
                    if (width==0) width=phase.length();
                    if (width<2 || phase.length()!=width || !ALLELES.matcher(phase).matches())
                        throw new IOException("Expected equal-length multihetsep haplotypes at "+path+" line "+rows);
                }
            }
        }
        if (rows==0) throw new VariantScoreAnalysis.Unavailable("The contig has no multihetsep sites. Check the callability mask and inputs");
        return new Input(width,rows,missingRows,ambiguousRows);
    }

    private static void infer(Path out,Map<String,String> opts,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String edition=FollowupSupport.required(opts,"edition");
        if (!BINARIES.containsKey(edition)) throw new IOException("Choose msmc-0.1.0 or msmc2-2.1.2");
        manifest.put("requested_edition",edition);
        String name=opts.get("executable");
        if (name==null || !Files.isRegularFile(Path.of(name)) || !Files.isExecutable(Path.of(name)))
            throw new VariantScoreAnalysis.Unavailable("Install the pinned Linux executable and supply its path using --executable. See ORIGINAL.md");
        Path exe=Path.of(name).toRealPath();
        String hash=FollowupSupport.hash(exe);
        manifest.put("executable_sha256",hash);
        if (opts.containsKey("runtime-sha256") || opts.containsKey("build-receipt")) {
            if (!edition.equals(CLASSIC)) throw new IOException("Use the original downloaded asset for msmc2-2.1.2");
            Path receipt=Path.of(FollowupSupport.required(opts,"build-receipt"));
            String expected=FollowupSupport.required(opts,"runtime-sha256");
            verifyBuildReceipt(receipt,hash,expected);
            Path help=out.resolve("runtime-help.txt");
            Process probe=new ProcessBuilder(exe.toString(),"-h").redirectErrorStream(true).redirectOutput(help.toFile()).start();
            try {
                if (!probe.waitFor(20,TimeUnit.SECONDS) || probe.exitValue()!=0
                        || !FollowupSupport.hash(help).equals("9dc07463542410f405a51000104333aa134014f5c46ce6df5128aa7c75652ec5"))
                    throw new VariantScoreAnalysis.Unavailable("Local classical-build help differs from the original tag. Verify the Git source and build receipt");
            } finally {
                if (probe.isAlive()) { probe.destroyForcibly();probe.waitFor(); }
            }
            manifest.put("runtime_provenance","User-supplied hash and classic source-build receipt; original command help verified");
            manifest.put("build_receipt_sha256",FollowupSupport.hash(receipt));
            if (!BINARIES.get(edition).equals(hash)) warnings.add("The local source build has a distinct executable hash. Keep its build receipt when comparing fitted rates across systems.");
        } else if (!BINARIES.get(edition).equals(hash)) {
            throw new VariantScoreAnalysis.Unavailable("Executable SHA-256 differs from the verified "+edition+" runtime. Restore the release described in ORIGINAL.md, or supply an explicit classical source-build hash and receipt");
        }
        Path list=Path.of(FollowupSupport.required(opts,"input-list")).toAbsolutePath().normalize();
        var files=new ArrayList<Path>();
        var info=new ArrayList<Map<String,Object>>();int width=0;long missingRows=0;
        for (String s:Files.readAllLines(list)) {
            if (s.isBlank()) continue;
            Path path=list.getParent().resolve(s.strip()).toRealPath();
            Input data=check(path);
            if (width==0) width=data.width;
            if (width!=data.width) throw new IOException("All contig files must contain the same number and ordering of haplotypes");
            files.add(path);
            var marker=new LinkedHashMap<String,Object>();
            marker.put("path",path.toString());marker.put("sha256",FollowupSupport.hash(path));marker.put("rows",data.rows);
            marker.put("rows_with_missing_bases",data.missingRows);marker.put("rows_with_phase_alternatives",data.ambiguousRows);
            missingRows+=data.missingRows;info.add(marker);
        }
        if (files.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No contig files specified. Put one multihetsep path per line");
        if (missingRows>0) warnings.add(missingRows+" input rows contain N or ?. Upstream treats a site as missing when an affected haplotype is selected.");
        List<String> options=arguments(edition,opts,width);
        manifest.put("upstream_options",options);
        manifest.put("contigs",info);manifest.put("haplotypes",width);
        manifest.put("input_list_sha256",FollowupSupport.hash(list));
        if (edition.equals(SECOND)) manifest.put("release_banner","2.1.1 (official v2.1.2 asset)");
        var command=new ArrayList<String>();command.add(exe.toString());command.addAll(options);
        command.addAll(List.of("-o","inference"));for (Path p:files) command.add(p.toString());
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path log=out.resolve("original-console.txt");
        Process worker;
        try {
            worker=new ProcessBuilder(command).directory(out.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Could not launch the verified "+edition+" binary. Run on Linux x86-64 and check its runtime dependencies");
        }
        try {
            if (!worker.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("MSMC timed out. Increase --timeout-seconds or use fewer inputs");
        } finally {
            if (worker.isAlive()) {worker.destroyForcibly();worker.waitFor();}
        }
        if (worker.exitValue()!=0) throw new IOException("Upstream "+edition+" exited "+worker.exitValue()+". Inspect the selected haplotypes, model and input files. " + tail(log));
        Path product=out.resolve("inference.final.txt");
        if (!Files.isRegularFile(product) || Files.size(product)==0)
            throw new VariantScoreAnalysis.Unavailable("Upstream returned no fitted table. Check informative segregating sites and the haplotype selection. " + tail(log));
        int rows=validateFinal(product,warnings);
        manifest.put("fitted_intervals",rows);manifest.put("fitted_table_sha256",FollowupSupport.hash(product));
    }

    static void verifyBuildReceipt(Path receipt,String actual,String expected) throws IOException {
        if (!actual.equals(expected) || !expected.matches("[a-f0-9]{64}"))
            throw new IOException("--runtime-sha256 must equal the executable file's full SHA-256");
        JsonObject doc;
        try (var reader=Files.newBufferedReader(receipt)) {
            doc=JsonParser.parseReader(reader).getAsJsonObject();
            if (!doc.get("edition").getAsString().equals(CLASSIC)
                    || !doc.get("sha256").getAsString().equals(actual)
                    || !doc.get("source_commit").getAsString().equals("26733ca6e40e2995fdeb8a11e626a33db298c4b9")
                    || !doc.get("source_archive_sha256").getAsString().equals("edfeb99680add89a6597707d8c523e1630ba1fc787ab6b71c28308a49e353b9c"))
                throw new IOException("The local build receipt does not match the classical source release and executable");
        } catch (RuntimeException ex) {
            throw new IOException("Supply a valid classical PROVENANCE.json produced by the build recipe",ex);
        }
    }

    private static String tail(Path path) throws IOException {
        try(var file=new java.io.RandomAccessFile(path.toFile(),"r")) {
            int length=(int)Math.min(file.length(),700);
            file.seek(file.length()-length);
            byte[] data=new byte[length];file.readFully(data);
            return new String(data,java.nio.charset.StandardCharsets.UTF_8).strip().replaceAll("\\s+"," ");
        }
    }

    static int validateFinal(Path path,List<String> warnings) throws IOException {
        try (var f=Files.newBufferedReader(path)) {
            String first=f.readLine();
            if (first==null) throw new VariantScoreAnalysis.Unavailable("Upstream produced an empty final table");
            String[] header=first.strip().split("\\s+");
            if (!Arrays.equals(header,new String[]{"time_index","left_time_boundary","right_time_boundary","lambda"})
                    && !Arrays.equals(header,new String[]{"time_index","left_time_boundary","right_time_boundary","lambda_00"})
                    && !Arrays.equals(header,new String[]{"time_index","left_time_boundary","right_time_boundary","lambda_00","lambda_01","lambda_11"}))
                throw new IOException("Unexpected original final-table header");
            int rows=0,unusable=0;
            for(String line;(line=f.readLine())!=null;) {
                if(line.isBlank()) continue;
                String[] x=line.strip().split("\\s+");
                if (x.length!=header.length || Integer.parseInt(x[0])!=rows)
                    throw new IOException("Invalid original final-table row at interval "+rows);
                for (int i=3;i<x.length;i++) {
                    String token=x[i].toLowerCase(java.util.Locale.ROOT);
                    if (token.contains("nan") || token.contains("inf") || !Double.isFinite(Double.parseDouble(token))
                            || Double.parseDouble(token)<=0) unusable++;
                }
                rows++;
            }
            if (rows==0) throw new VariantScoreAnalysis.Unavailable("Upstream produced no fitted intervals. Check data and model");
            if (unusable>0) warnings.add(unusable+" nonpositive or nonfinite rate estimates in the original table. Inspect the fit and informative sites before scaling.");
            return rows;
        }
    }
}
