/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

import static org.jlinalg.cli.FollowupSupport.*;

final class BclFastqCli {
    private BclFastqCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    bcl-fastq --run RUN_FOLDER --sample-sheet V1.csv --out NEW_DIR
                      [--lanes 1,2] [--tiles 1101,1102] [--mismatches 0|1|2]
                      [--i5-orientation sequenced|reverse-complement] [--assume-pass true|false]
                    Native untrimmed conversion of per-tile BCL, NextSeq aggregated BCL and two-bit quality CBCL v1.
                    Dual-index runs require an explicit i5 orientation. See docs/bcl-fastq.md.
                    """);return 0;
        }
        try {
            var o=options(args,Set.of("run","sample-sheet","out","lanes","tiles","mismatches","i5-orientation","assume-pass"));
            Path root=Path.of(required(o,"run")).toRealPath(),sheet=Path.of(required(o,"sample-sheet")).toRealPath();
            Path destination=Path.of(required(o,"out")).toAbsolutePath().normalize();
            Path parent=destination.getParent();
            while(parent!=null && !Files.exists(parent)) parent=parent.getParent();
            if(parent==null || parent.toRealPath().resolve(parent.relativize(destination)).normalize().startsWith(root))
                throw new IOException("Choose an output directory outside the source run");
            int mismatch=integer(o,"mismatches",1,0,2);
            boolean assume=bool(o,"assume-pass",false);
            int[] status={0};
            transaction(o,"bcl-fastq",(dir,manifest)->{
                Path pending=Files.createDirectory(dir.resolve("pending"));
                try {
                    Map<Path,String> sources=new LinkedHashMap<>();
                    sources.put(root.resolve("RunInfo.xml"),hash(root.resolve("RunInfo.xml")));sources.put(sheet,hash(sheet));
                    BclRun run=BclRun.open(root);
                    var samples=new BclSampleSheet(sheet,run,mismatch,o.get("i5-orientation"));
                    List<String> warnings=new ArrayList<>();
                    writeResults(run, run, samples, pending, o, assume, sources, warnings, true);
                    RegenieRuntime.verify(sources);
                    try(var sourceList=Files.newBufferedWriter(dir.resolve("inputs.tsv"))) {
                        sourceList.write("sha256\tfile\n");
                        for(var e:sources.entrySet()) FollowupSupport.row(sourceList,new String[]{e.getValue(),e.getKey().toString()});
                    }
                    Files.move(pending,dir.resolve("results"));
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                    if(!warnings.isEmpty()){Files.write(dir.resolve("WARNINGS.md"),warnings);err.println("BCL-FASTQ WARNING. "+String.join(" ",warnings));}
                } catch(Exception e) {
                    status[0]=2;manifest.put("analysis_status","failed");
                    if(Files.exists(pending)) try(var files=Files.walk(pending)){for(Path f:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);}
                    String warning="BCL-FASTQ FAILED. "+(e instanceof EOFException?"Truncated base-call, filter or position file":e.getMessage())+". Check the run layout and sample sheet, then retry in a new directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"),warning+"\n");err.println(warning);
                }
            });return status[0];
        } catch(Exception e){err.println("BCL-FASTQ FAILED. "+e.getMessage());return 2;}
    }

    static void writeResults(BclRun run, BclRun projected, BclSampleSheet samples, Path pending,
                             Map<String,String> o, boolean assume, Map<Path,String> sources,
                             List<String> warnings, boolean allowCbcl) throws IOException {
        BclCbcl cbcl=new BclCbcl();
        var aggregated = new HashMap<Integer,BclLaneInput>();
        if (!allowCbcl) {
            for (int lane : BclRun.numbers(o.get("lanes"))) {
                Path cycle = run.lane(new BclRun.Tile(lane, 0)).resolve("C1.1");
                if (Files.isDirectory(cycle)) try (var files=Files.newDirectoryStream(cycle,"*.cbcl")) {
                    if (files.iterator().hasNext()) throw new VariantScoreAnalysis.Unavailable(
                            "Native sample-sheet demultiplexing accepts per-tile BCL and NextSeq 500/550 lane BCL. Use an eligible BCL Convert runtime for CBCL");
                }
            }
        }
        List<BclRun.Tile> tiles=run.select(o.get("lanes"),o.get("tiles"),cbcl,sources,aggregated);
        Map<String,Long> sampleYield=new TreeMap<>();
        try(var tileStats=Files.newBufferedWriter(pending.resolve("tiles.tsv"));var outputs=new Outputs(pending)) {
            tileStats.write("lane\ttile\traw_clusters\tpassing_clusters\tassigned\tundetermined\tfilter\n");
            BclLaneInput.readSelected(run, tiles, aggregated, assume, sources, cbcl, (tile,input) -> {
                List<BclSampleSheet.Entry> entries=samples.lanes.get(tile.lane());
                if(entries==null) throw new IOException("No sample-sheet rows apply to lane "+tile.lane());
                for(var e:entries) sampleYield.putIfAbsent(tile.lane()+"\t"+e.sample().id(),0L);
                sampleYield.putIfAbsent(tile.lane()+"\tUndetermined",0L);
                long[] count=convert(projected,tile,input,samples,entries,outputs,sampleYield);
                String pf=input.filter==null?"assumed-pass":"measured";
                if(input.filter==null) warnings.add("Lane "+tile.lane()+", tile "+tile.number()+": missing filter. All "+input.clusters+" clusters were treated as passing.");
                tileStats.write(tile.lane()+"\t"+tile.number()+"\t"+input.clusters+"\t"+count[0]+"\t"+(count[0]-count[1])+"\t"+count[1]+"\t"+pf+"\n");
                if(count[0]==0) warnings.add("No passing clusters in lane "+tile.lane()+", tile "+tile.number()+". Check the filter.");
            });
        }
        try(var report=Files.newBufferedWriter(pending.resolve("samples.tsv"))) {
            report.write("lane\tsample_id\tpassing_clusters\n");
            for(var entry:sampleYield.entrySet()) report.write(entry.getKey()+"\t"+entry.getValue()+"\n");
        }
        long unassigned=sampleYield.entrySet().stream().filter(e->e.getKey().endsWith("\tUndetermined")).mapToLong(Map.Entry::getValue).sum();
        if(unassigned>0) warnings.add(unassigned+" passing clusters were undetermined. Check index sequences, mismatch allowance and dual-index orientation before downstream analysis.");
    }

    private static long[] convert(BclRun run,BclRun.Tile tile,BclTile input,BclSampleSheet sheet,
            List<BclSampleSheet.Entry> entries,Outputs outputs,Map<String,Long> counts) throws IOException {
        var indexes=run.reads().stream().filter(BclRun.Read::index).toList();
        var templates=run.reads().stream().filter(r->!r.index()).toList();
        String prefix="@"+run.prefix()+":"+tile.lane()+":"+tile.number()+":";
        var assigned=new HashMap<String,BclSampleSheet.Sample>();
        var perSample=new LinkedHashMap<BclSampleSheet.Sample,Long>();
        long pass=0,unknown=0;
        String laneName=BclRun.laneName(tile.lane());
        boolean indexed=!entries.get(0).i7().isEmpty();
        for(int start=0;start<input.clusters;) {
            int block=Math.min(BclTile.BLOCK,input.clusters-start);input.readBlock(block);
            for(int c=0;c<block;c++) {
                long xy=input.xy[c];
                if(!input.passing[c]) continue;
                pass++;
                String i7=indexed?bases(input.calls,c,indexes.get(0),false):"";
                String i5=indexed && indexes.size()>1?bases(input.calls,c,indexes.get(1),false):"";
                String index=i5.isEmpty()?i7:i7+"+"+i5;
                if(assigned.size()>32768) assigned.clear();
                BclSampleSheet.Sample sample=assigned.computeIfAbsent(index,k->sheet.assign(entries,i7,i5));
                if(sample.number()==0) unknown++;
                perSample.merge(sample,1L,Long::sum);
                String cluster=prefix+(int)(xy>>32)+":"+(int)xy;
                for(int i=0;i<templates.size();i++) {
                    var read=templates.get(i);
                    var w=outputs.writer(sample,laneName,i+1);
                    w.write(cluster+" "+(i+1)+":N:0:"+(indexed?index:Integer.toString(sample.number()))+"\n");
                    w.write(bases(input.calls,c,read,false));w.write("\n+\n");w.write(bases(input.calls,c,read,true));w.write('\n');
                }
            }
            start+=block;
        }
        for(var e:perSample.entrySet()) counts.merge(tile.lane()+"\t"+e.getKey().id(),e.getValue(),Long::sum);
        return new long[]{pass,unknown};
    }
    private static String bases(byte[][] calls,int cluster,BclRun.Read read,boolean quality) {
        char[] text=new char[read.length()];
        for(int i=0;i<text.length;i++){
            int b=calls[read.start()+i][cluster]&255;
            text[i]=quality?(b==0?'#':(char)(33+(b>>>2))):(b==0?'N':"ACGT".charAt(b&3));
        }
        return new String(text);
    }
    private static final class Outputs implements AutoCloseable {
        final Path root;
        final Map<String,Path> paths=new HashMap<>();
        final LinkedHashMap<Path,BufferedWriter> open=new LinkedHashMap<>(64,0.75f,true);
        Outputs(Path root){this.root=root;}
        BufferedWriter writer(BclSampleSheet.Sample sample,String lane,int read) throws IOException {
            String key=sample.number()+":"+lane+":"+read;
            Path path=paths.get(key);
            if(path==null) {
                Path dir=root;
                if(!sample.project().isEmpty()) dir=dir.resolve(sample.project());
                if(!sample.id().equals(sample.name())) dir=dir.resolve(sample.id());
                Files.createDirectories(dir);
                path=dir.resolve(sample.name()+"_S"+sample.number()+"_"+lane+"_R"+read+"_001.fastq.gz");
                paths.put(key,path);
            }
            BufferedWriter writer=open.get(path);
            if(writer==null) {
                if(open.size()>=64) {var it=open.values().iterator();it.next().close();it.remove();}
                var bytes=Files.newOutputStream(path,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
                writer=new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(new BufferedOutputStream(bytes,65536),65536),StandardCharsets.US_ASCII),65536);
                open.put(path,writer);
            }
            return writer;
        }
        public void close() throws IOException {
            IOException failure=null;
            for(var writer:open.values()) try{writer.close();}catch(IOException e){if(failure==null)failure=e;else failure.addSuppressed(e);}
            if(failure!=null)throw failure;
        }
    }
}
