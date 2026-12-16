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
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Runs the original distribution in a fresh attempt directory. */
final class PopLdDecayOriginal {
    private PopLdDecayOriginal() {}

    private record Release(String binary, String one, String multi, boolean legacy) {}
    private static final String ONE = "12d7fdaafe5ed8b913c70ee66d79afbf5b6a5efa831d146fe4a1505bc24adb7b";
    private static final String MULTI = "d8c59c65524d47801bdeaef02aaac912af662388099d534cb6d7fde425f65e02";
    private static final Map<String,Release> RELEASES = Map.of(
        "3.26", new Release("03353520f70508f94942cf92e590608880340d538fa7b949b483d109fe2c0eb0",
            "8c9baf116bfdb9f722872f8ab2bff30711aba593e6ed4409f7e1eece7723afe9",
            "cfa0a90fa1e2f499dc5594ef37b9c62101b773651a4b5901ff01f32e6f6f9aea",true),
        "3.41", new Release("adc4197d6c8c5663ceef08b4f4d7dacb471619fd4fd84c70b501b727c9b9e264",ONE,MULTI,false),
        "3.42", new Release("bebf86368258426bd9810138a7fb097a83a75bf9b9d63314fd37f0f5d97982e1",ONE,MULTI,false));
    private static final String HELP = """
        poplddecay stats-original --vcf FILE [--samples FILE] [--max-distance-kb N] [--maf F] [--het F] [--miss F] [--out-type N]
        poplddecay plot-one-original --stat FILE | --list FILE
        poplddecay plot-multi-original --list FILE
        All operations use --runtime-version 3.26|3.41|3.42 --runtime-dir BIN_DIRECTORY --out DIR [--timeout-seconds N].
        Original output types are 0-5 for 3.26 (-OutPairLD) and 1-8 for 3.41/3.42 (-OutType).
        The one-population list contains one stat path per line. The multi-population list contains stat path, TAB, population.
        Plot settings: --bin1 BP --bin2 BP --break BP --max-x-kb N --method MeanBin|MedianBin|PercentileBin|HW
                       --measure r2|D|both --percent F. Version 3.26 exposes only its original MeanBin plot.
        Results include result.stat.gz and any requested result.LD.gz, or curve.pdf, curve.png, curve.r and plot data.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            boolean stats=op.equals("stats-original");
            if (!stats && !Set.of("plot-one-original","plot-multi-original").contains(op))
                throw new IllegalArgumentException("Choose stats-original, plot-one-original or plot-multi-original");
            var keys=new HashSet<>(Set.of("out","runtime-version","runtime-dir","timeout-seconds"));
            keys.addAll(stats ? Set.of("vcf","samples","max-distance-kb","maf","het","miss","out-type")
                : Set.of("list","stat","bin1","bin2","break","max-x-kb","method","measure","percent"));
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("PopLDdecay",op,options,out,err,
                (work,manifest,warnings)->execute(op,options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See poplddecay --help.");
            return 2;
        }
    }

    private static Path readable(Path path) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable file "+path);
        return path.toRealPath();
    }

    private static Path verified(Path path, String digest) throws IOException {
        Path file=readable(path);
        if (!FollowupSupport.hash(file).equals(digest))
            throw new VariantScoreAnalysis.Unavailable("Install the unmodified, matching original distribution and point --runtime-dir to its bin directory; checksum differs for "+file.getFileName());
        return file;
    }

    private static BufferedReader text(Path path) throws IOException {
        var stream=new BufferedInputStream(Files.newInputStream(path));
        try {
            stream.mark(2);
            boolean gz=stream.read()==0x1f && stream.read()==0x8b;
            stream.reset();
            return new BufferedReader(new InputStreamReader(gz?new GZIPInputStream(stream,65536):stream,StandardCharsets.UTF_8),65536);
        } catch (IOException ex) { stream.close(); throw ex; }
    }

    static List<String> samples(Path vcf, Path list) throws IOException {
        Set<String> all=new HashSet<>();
        try (var in=text(vcf)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.startsWith("##")) continue;
                String[] header=line.split("\t",-1);
                if (header.length<12 || !header[0].equals("#CHROM") || !header[8].equals("FORMAT"))
                    throw new IOException("Expected a tab-separated #CHROM VCF header with at least three samples");
                for (int i=9;i<header.length;i++)
                    if (header[i].isBlank() || !all.add(header[i])) throw new IOException("VCF sample IDs must be nonempty and unique");
                break;
            }
        }
        if (all.isEmpty()) throw new IOException("Missing #CHROM VCF header");
        if (list==null) return List.copyOf(all);
        var selected=new java.util.LinkedHashSet<String>();
        try (var in=text(list)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                for (String id:line.strip().split("\\s+"))
                    if (!all.contains(id) || !selected.add(id))
                        throw new IOException("Unknown or duplicate --samples ID: "+id);
            }
        }
        if (selected.size()<3) throw new IOException("Select at least three distinct VCF sample IDs");
        return List.copyOf(selected);
    }

    private static String fraction(Map<String,String> opts,String key,double upper) throws IOException {
        String value=opts.get(key);
        double number;
        try { number=Double.parseDouble(value); }
        catch (NumberFormatException e) { throw new IOException("Invalid fraction for --"+key); }
        if (!Double.isFinite(number) || number<0 || number>upper)
            throw new IOException("--"+key+" must be between zero and "+upper);
        return Double.toString(number);
    }

    private static void link(Path file, Path destination) throws IOException {
        try { Files.createSymbolicLink(destination,file); }
        catch (IOException | UnsupportedOperationException e) { Files.copy(file,destination); }
    }

    private static void process(List<String> cmd,Path work,int timeout) throws Exception {
        Path log=work.resolve("upstream.log");
        Process child;
        try { child=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not start "+cmd.get(0)+". Install the original platform executable or Perl as appropriate"); }
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original process timed out after "+timeout+" seconds");
        } finally {
            if (child.isAlive()) {
                var descendants=child.descendants().toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
        }
        String diagnostic=null;
        try (var lines=Files.newBufferedReader(log)) {
            for (String line; (line=lines.readLine())!=null;) {
                if (line.contains("Execution halted") || line.startsWith("Error in ") || line.startsWith("Error:") ||
                        line.contains("can't open") || line.contains("Can't find the [ Rscript ]") ||
                        line.contains("sh: 1: gzip: not found")) diagnostic=line.strip();
            }
        }
        if (diagnostic!=null && (diagnostic.contains("Rscript ]") || diagnostic.contains("gzip: not found")))
            throw new VariantScoreAnalysis.Unavailable("Install Rscript and gzip for the original Perl plotter");
        if (diagnostic!=null || child.exitValue()!=0) throw new IOException("Original process exit "+child.exitValue()+
            (diagnostic==null ? ". Check the chosen input format and release" : ": "+diagnostic));
    }

    private static long records(Path file,String prefix) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Original program did not create "+file.getFileName());
        long n=0;
        try (var in=text(file)) {
            String first=in.readLine();
            if (first==null || !first.startsWith(prefix)) throw new IOException("Unexpected header in "+file.getFileName());
            for (String line; (line=in.readLine())!=null;) if (!line.isBlank() && !line.startsWith("#")) n++;
        }
        return n;
    }

    private static void stats(Map<String,String> opts,Path binary,Release release,Path work,Map<String,Object> manifest,int timeout,List<String> warnings) throws Exception {
        if (!Files.isExecutable(binary)) throw new VariantScoreAnalysis.Unavailable("Enable execution on the supplied original binary");
        int mode=FollowupSupport.integer(opts,"out-type",release.legacy?0:1,release.legacy?0:1,release.legacy?5:8);
        int kb=FollowupSupport.integer(opts,"max-distance-kb",300,1,Integer.MAX_VALUE/1000);
        Path vcf=readable(Path.of(FollowupSupport.required(opts,"vcf")));
        Path subset=opts.containsKey("samples")?readable(Path.of(opts.get("samples"))):null;
        List<String> selected=samples(vcf,subset);
        List<String> cmd=new ArrayList<>(List.of(binary.toString(),"-InVCF","input.vcf","-OutStat","result","-MaxDist",Integer.toString(kb),
            release.legacy?"-OutPairLD":"-OutType",Integer.toString(mode)));
        for (String key:List.of("maf","het","miss")) if (opts.containsKey(key)) {
            String flag=switch(key) {case "maf"->"-MAF"; case "het"->"-Het"; default->"-Miss";};
            cmd.addAll(List.of(flag,fraction(opts,key,key.equals("maf")?0.5:1)));
        }
        manifest.put("vcf_sha256",FollowupSupport.hash(vcf));
        manifest.put("selected_samples",selected.size());
        Path input=work.resolve("input.vcf"), ids=work.resolve("selected.txt");
        try {
            link(vcf,input);
            if (subset!=null) {
                manifest.put("samples_sha256",FollowupSupport.hash(subset));
                Files.write(ids,selected);
                cmd.addAll(List.of("-SubPop","selected.txt"));
            }
            process(cmd,work,timeout);
        } finally { Files.deleteIfExists(input); Files.deleteIfExists(ids); }
        long rows=records(work.resolve("result.stat.gz"),"#Dist\t");
        manifest.put("summary_rows",rows);
        if (rows==0) throw new VariantScoreAnalysis.Unavailable("No qualifying within-chromosome pairs. Check sample selection, genotype variation, filters and maximum distance");
        boolean pairs=release.legacy ? mode!=0 && mode!=2 : mode==3 || mode>=6;
        if (pairs) {
            long pairRows=records(work.resolve("result.LD.gz"),"#chr\t");
            if (pairRows==0) throw new IOException("Original pair table is empty despite a populated distance table");
            manifest.put("pair_rows",pairRows);
        }
        manifest.put("original_arguments",cmd.subList(1,cmd.size()));
        // Surface source warnings without copying a large per-pair progress log to the terminal.
        try (var log=Files.newBufferedReader(work.resolve("upstream.log"))) {
            for (String line; (line=log.readLine())!=null;) if (line.toLowerCase(Locale.ROOT).startsWith("warning"))
                warnings.add(line.strip()+". See upstream.log for the original filtering report.");
        }
    }

    static boolean groupAllowed(String group) {
        return group.matches("[A-Za-z][A-Za-z0-9_]*") &&
            !Set.of("r","pdf","png","bin","rrtmp","ddtmp","rdtmp").contains(group.toLowerCase(Locale.ROOT));
    }

    private record Stat(Path file,String group) {}
    private static List<Stat> inputs(boolean multi,Map<String,String> opts) throws IOException {
        if (opts.containsKey("stat")==opts.containsKey("list") || (multi && !opts.containsKey("list")))
            throw new IOException(multi ? "Supply --list with stat path TAB population on each line" : "Supply exactly one of --stat or --list");
        if (opts.containsKey("stat")) return List.of(new Stat(readable(Path.of(opts.get("stat"))),""));
        Path list=readable(Path.of(opts.get("list")));
        var files=new ArrayList<Stat>();
        var groups=new HashSet<String>();
        try (var lines=text(list)) {
            for (String line; (line=lines.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] row=multi ? line.strip().split("\t",-1) : new String[]{line.strip()};
                if (multi && row.length==1) row=line.strip().split("\\s+",-1);
                if (row.length!=(multi?2:1)) throw new IOException("Malformed input list row. Use one stat path"+(multi?" plus TAB and a population":""));
                String g=multi?row[1]:"";
                if (multi && (!groupAllowed(g) || !groups.add(g)))
                    throw new IOException("Choose distinct population labels of letters, digits and underscores starting with a letter. Reserve r, pdf, png, bin and temporary output suffixes");
                files.add(new Stat(readable(list.getParent().resolve(row[0])),g));
            }
        }
        if (files.isEmpty()) throw new IOException("The plot input list is empty");
        return files;
    }

    private static final java.util.regex.Pattern NUMBER=java.util.regex.Pattern.compile(
        "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    static void checkStat(Path input,boolean legacy,String method) throws IOException {
        try (var in=text(input)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty stat input "+input);
            boolean header=line.startsWith("#Dist");
            if (!header && !legacy) throw new IOException("Expected #Dist on the first stat line");
            int columns=line.strip().split("\\s+").length;
            if (legacy && columns!=6 || columns!=3 && columns!=5 && columns!=6)
                throw new IOException("Expected a supported original stat table; 3.26 requires six columns");
            if (columns==6 && !method.equals("MeanBin"))
                throw new IOException("Use MeanBin for six-column summaries, or regenerate count histograms with -OutType 4/5");
            if (header) line=in.readLine();
            if (columns!=6) {
                if (line==null || !line.matches("#2SampleSize\\s+[1-9][0-9]*\\s*"))
                    throw new IOException("Expected a positive #2SampleSize count after the histogram header");
                line=in.readLine();
            }
            boolean populated=false;
            for (;line!=null;line=in.readLine()) {
                if (line.isBlank()) continue;
                String[] fields=line.strip().split("\\s+");
                if (fields.length!=columns) throw new IOException("Inconsistent stat table width in "+input);
                for (int i=0;i<fields.length;i++) {
                    String value=fields[i];
                    if (columns==6 && (i==2 || i==4) && value.equals("NA")) continue;
                    if (!NUMBER.matcher(value).matches() || !Double.isFinite(Double.parseDouble(value)))
                        throw new IOException("Invalid numeric stat value in "+input);
                }
                populated=true;
            }
            if (!populated) throw new VariantScoreAnalysis.Unavailable("No observations in "+input+". Generate qualifying LD pairs before plotting");
        }
    }

    private static boolean compressed(Path input) throws IOException {
        try (var in=Files.newInputStream(input)) { return in.read()==0x1f && in.read()==0x8b; }
    }

    private static void figure(Path file,byte[] signature) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Original plotter did not create "+file.getFileName()+". Check the stat format, plot method and installed Rscript");
        try (var in=Files.newInputStream(file)) {
            if (!Arrays.equals(in.readNBytes(signature.length),signature))
                throw new IOException("Incomplete original figure "+file.getFileName());
        }
    }

    private static void plot(boolean multi,Map<String,String> opts,Path script,Release release,Path work,Map<String,Object> manifest,int timeout) throws Exception {
        String method=opts.getOrDefault("method","MeanBin"), measure=opts.getOrDefault("measure","r2");
        if (!Set.of("MeanBin","MedianBin","PercentileBin","HW").contains(method) || !Set.of("r2","D","both").contains(measure))
            throw new IOException("Choose a documented --method and --measure");
        if (release.legacy && (!method.equals("MeanBin") || !measure.equals("r2") || opts.containsKey("percent")))
            throw new IOException("3.26 only exposes its original MeanBin plot. Use the default measure; it draws r² and retains available D' in its bin table");
        if (opts.containsKey("percent") && !method.equals("PercentileBin"))
            throw new IOException("--percent applies to PercentileBin only");
        var cmd=new ArrayList<>(List.of("perl",script.toString(),"-output","curve","-keepR"));
        if (!release.legacy) cmd.addAll(List.of("-method",method,"-measure",measure));
        if (opts.containsKey("percent")) {
            String percent=fraction(opts,"percent",1);
            if (Double.parseDouble(percent)==0) throw new IOException("Supply --percent greater than zero; the original script replaces zero with 0.5");
            cmd.addAll(List.of("-percent",percent));
        }
        for (String key:List.of("bin1","bin2","break","max-x-kb")) if (opts.containsKey(key)) {
            int n=FollowupSupport.integer(opts,key,1,1,Integer.MAX_VALUE);
            cmd.addAll(List.of(key.equals("max-x-kb")?"-maxX":"-"+key,Integer.toString(n)));
        }
        var stats=inputs(multi,opts);
        var staged=new ArrayList<Path>();
        var members=new ArrayList<Map<String,String>>();
        try {
            var listRows=new ArrayList<String>();
            for (Stat stat:stats) {
                checkStat(stat.file,release.legacy,method);
                String name="table"+members.size()+(compressed(stat.file)?".stat.gz":".stat");
                Path target=work.resolve(name);
                link(stat.file,target);
                staged.add(target);
                listRows.add(name+(multi?"\t"+stat.group:""));
                members.add(Map.of("alias",name,"population",stat.group,"sha256",FollowupSupport.hash(stat.file)));
            }
            if (opts.containsKey("stat")) cmd.addAll(List.of("-inFile",listRows.get(0)));
            else {
                Path list=work.resolve("tables.list");
                Files.write(list,listRows); staged.add(list);
                cmd.addAll(List.of("-inList","tables.list"));
            }
            process(cmd,work,timeout);
        } finally { for (Path file:staged) Files.deleteIfExists(file); }
        figure(work.resolve("curve.png"),new byte[]{(byte)137,80,78,71,13,10,26,10});
        figure(work.resolve("curve.pdf"),"%PDF-".getBytes(StandardCharsets.US_ASCII));
        if (!Files.isRegularFile(work.resolve("curve.r"))) throw new IOException("The original plotter did not retain its generated R script");
        manifest.put("original_arguments",cmd.subList(2,cmd.size()));
        manifest.put("plot_inputs",members);
    }

    private static void execute(String op,Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String version=FollowupSupport.required(opts,"runtime-version");
        Release release=RELEASES.get(version);
        if (release==null) throw new IOException("Select --runtime-version 3.26, 3.41 or 3.42");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        if (!opts.containsKey("runtime-dir")) throw new VariantScoreAnalysis.Unavailable("Supply --runtime-dir with the chosen original distribution's bin directory");
        Path dir=Path.of(opts.get("runtime-dir"));
        Path binary=verified(dir.resolve("PopLDdecay"),release.binary);
        manifest.put("runtime_version",version);
        manifest.put("original_binary_sha256",release.binary);
        if (op.equals("stats-original")) stats(opts,binary,release,work,manifest,timeout,warnings);
        else {
            boolean multi=op.equals("plot-multi-original");
            String file=multi ? (release.legacy?"Plot_MutiPop.pl":"Plot_MultiPop.pl") : "Plot_OnePop.pl";
            String hash=multi?release.multi:release.one;
            Path script=verified(dir.resolve(file),hash);
            manifest.put("original_script",file); manifest.put("original_script_sha256",hash);
            plot(multi,opts,script,release,work,manifest,timeout);
        }
    }
}
