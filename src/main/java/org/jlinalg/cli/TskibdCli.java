/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class TskibdCli {
    static final String COMMIT="5287c26028ee0c041aaf625b85107ca5cbcf760b";
    static final String HELP="""
            tskibd extract-original --trees FILE (--bp-per-cm N | --map FILE) --sample-window BP --min-cm X --out NEW
              [--chromosome 1 --executable FILE --timeout-seconds 86400]
            Extract ancestral sharing from fully coalesced binary tskit .trees with the original v0.0.2.
            The genetic map is a headerless pair of bp and cM columns. Minimum cM is strict.
            Results: segments.ibd, segments.map, segments.log. See docs/literature/tskibd/ORIGINAL.md.
            """;
    private static final Set<String> KEYS=Set.of("trees","bp-per-cm","map","sample-window","min-cm","out","chromosome","executable","timeout-seconds");
    private static final Set<String> QUALIFIED=Set.of("aca9424bd15ad2bfb3ade5c8a9249c9015bd1ee93afc40b314fcdccd85612b6b",
            "00f1d5f1bcb3093da3475a59102f8319fce5911e7cb8ef0039065cb44d8c40c5","2a8423b29ce1d8fb4361798cf1868b037b2d38a93530683e77b3dbc930793066");
    private TskibdCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);out.print(TskibdExtract.HELP);out.print(TskibdGridCli.HELP);return 0;
        }
        if (args[0].equals("extract")) return TskibdExtract.run(args,out,err);
        if (args[0].equals("count-grid")) return TskibdGridCli.run(args,out,err);
        if (!args[0].equals("extract-original")) {err.println("FAIL2. Unknown operation. See tskibd --help.");return 2;}
        if (args.length==1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),KEYS);
            return VariantScoreAnalysis.execute("tskibd",args[0],opts,out,err,(work,m,w)->extract(opts,work,m,w));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See tskibd --help.");return 2;}
    }

    private static Path file(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Provide a readable --"+key+" file: "+path);
        return path;
    }

    static String authenticate(Path exe) throws IOException {
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe))
            throw new VariantScoreAnalysis.Unavailable("Install the original tskibd v0.0.2 executable and select it with --executable. See docs/literature/tskibd/ORIGINAL.md");
        var hash=FollowupSupport.hash(exe);
        if (!QUALIFIED.contains(hash)) {
            Path receipt=exe.resolveSibling("tskibd-0.0.2.sha256");
            if (!Files.isRegularFile(receipt) || Files.size(receipt)>512 ||
                    !Files.readString(receipt).strip().equals(COMMIT+" "+hash))
                throw new VariantScoreAnalysis.Unavailable("Unverified tskibd binary. Rebuild the pinned sources with tools/literature/tskibd/build_original.py and keep its adjacent checksum receipt");
        }
        return hash;
    }

    private static void extract(Map<String,String> opts,Path work,Map<String,Object> m,List<String> warnings) throws Exception {
        if (opts.containsKey("bp-per-cm")==opts.containsKey("map"))
            throw new IllegalArgumentException("Choose exactly one of --bp-per-cm or --map");
        long window=Long.parseLong(FollowupSupport.required(opts,"sample-window"));
        if (window<1 || window>TskibdRate.UINT_MAX) throw new IllegalArgumentException("--sample-window must be in 1..4294967295 bp");
        double min=Double.parseDouble(FollowupSupport.required(opts,"min-cm"));
        if (!Double.isFinite(min) || min<0) throw new IllegalArgumentException("--min-cm must be finite and nonnegative");
        int chr=FollowupSupport.integer(opts,"chromosome",1,1,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,604800);
        Path ts=file(opts,"trees"),map=opts.containsKey("map")?file(opts,"map"):null;
        long scale=map==null?Long.parseLong(opts.get("bp-per-cm")):-1;
        TskibdRate rate=map==null?TskibdRate.constant(scale):TskibdRate.read(map);
        String defaultExe=java.io.File.separatorChar=='\\'?"tskibd.exe":"tskibd";
        Path exe=Path.of(opts.getOrDefault("executable",Path.of(System.getProperty("user.home"),".local","share","omicsmatic","tskibd","0.0.2","bin",defaultExe).toString())).toAbsolutePath().normalize();
        m.put("executable_sha256",authenticate(exe));m.put("upstream_commit",COMMIT);
        String treeHash=FollowupSupport.hash(ts), mapHash=map==null?null:FollowupSupport.hash(map);
        int samples=TskibdTrees.validate(ts);
        double[] times;
        long length;
        try (var ks=new TskitKastore(ts)) {
            length=(long)ks.doubles("sequence_length")[0];times=ks.doubles("nodes/time");
        }
        var command=List.of(exe.toString(),Integer.toString(chr),map==null?Long.toString(scale):map.toString(),
                Long.toString(window),Double.toString(min),ts.toString(),"segments");
        m.put("upstream_arguments",command);m.put("input_sha256",treeHash);m.put("samples",samples);m.put("sequence_length_bp",length);
        Path log=work.getParent().resolve("upstream.log");
        Process child;
        try {child=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("The original binary or platform runtime cannot start. See ORIGINAL.md. "+e.getMessage());}
        int status;
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original tskibd exceeded --timeout-seconds. Inspect upstream.log");
            status=child.exitValue();
        } finally {if (child.isAlive()) {child.destroyForcibly();child.waitFor();}}
        if (status!=0) throw new IOException("Original tskibd exited "+status+". Inspect upstream.log and verify that the input is a supported fully coalesced .trees file");
        long segments=verify(work.resolve("segments.ibd"),samples,times,length,min,rate);
        verifyMap(work.resolve("segments.map"),chr,length,scale);
        if (!Files.isRegularFile(work.resolve("segments.log")) || Files.size(work.resolve("segments.log"))==0) throw new IOException("Missing genuine tskibd run log");
        if (map!=null) {
            if (!mapHash.equals(FollowupSupport.hash(map))) throw new IOException("Input genetic map changed during extraction");
            m.put("input_map_sha256",mapHash);
            warnings.add("Stock v0.0.2 writes negative coordinates to its auxiliary segments.map in map-file mode. For downstream interpolation use your supplied --map; segment filtering used that input map.");
        }
        if (segments==0) warnings.add("No segments exceeded the strict minimum cM at the sampled trees. The genuine header-only table is preserved.");
        if (!treeHash.equals(FollowupSupport.hash(ts))) throw new IOException("Tree sequence changed during extraction");
        m.put("upstream_status",status);m.put("segments",segments);
    }

    static long verify(Path report,int samples,double[] times,long length,double min,TskibdRate rate) throws IOException {
        try (var reader=Files.newBufferedReader(report)) {
            if (!"Id1\tId2\tStart\tEnd\tAncestor\tTmrca\tHasMutation".equals(reader.readLine())) throw new IOException("Missing original seven-column IBD header");
            long rows=0;
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=7) throw new IOException("Expected seven segment columns at data row "+(rows+1));
                int a=Integer.parseInt(f[0]),b=Integer.parseInt(f[1]),ancestor=Integer.parseInt(f[4]);
                long start=Long.parseLong(f[2]),end=Long.parseLong(f[3]);
                double time=Double.parseDouble(f[5]);
                if (b<0 || a<=b || a>=samples || start<0 || end<=start || end>length || !(rate.toCm(end)-rate.toCm(start)>min) ||
                        ancestor<0 || ancestor>=times.length || !near(time,times[ancestor]) || !(f[6].equals("0") || f[6].equals("1")))
                    throw new IOException("Invalid original pair, interval, minimum length, ancestral node/time or mutation flag at data row "+(rows+1));
                rows++;
            }
            return rows;
        } catch (NumberFormatException e) {throw new IOException("Malformed numeric value in original IBD table",e);}
    }

    static void verifyMap(Path path,int chr,long length,long scale) throws IOException {
        try (var in=Files.newBufferedReader(path)) {
            for (long bp:new long[]{1,length}) {
                String row=in.readLine();String[] f=row==null?new String[0]:row.trim().split("\\s+");
                if (f.length!=4 || !f[0].equals(Integer.toString(chr)) || !f[1].equals(".") ||
                        Long.parseLong(f[3])!=bp || !near(Double.parseDouble(f[2]),(double)bp/scale))
                    throw new IOException("Invalid two-point original segments.map");
            }
            if (in.readLine()!=null) throw new IOException("Unexpected extra original map rows");
        } catch (NumberFormatException e) {throw new IOException("Malformed original map coordinates",e);}
    }

    private static boolean near(double observed,double original) {
        return Double.isFinite(observed) && Math.abs(observed-original)<=Math.max(5.01e-6*Math.abs(original),Math.ulp(original));
    }
}
