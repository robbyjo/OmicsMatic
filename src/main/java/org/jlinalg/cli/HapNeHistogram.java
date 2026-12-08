/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.hapne.HapNeRegions;
import org.jlinalg.hapne.HapNeRegions.Arm;
import static org.jlinalg.cli.FollowupSupport.*;

final class HapNeHistogram {
    private HapNeHistogram() {}
    private static final class Counts {
        final long[] bins=new long[40];
        long rows,belowMinimum,outOfRange,kept;
        void add(double length,double minimum) throws IOException {
            if (!Double.isFinite(length) || length<0) throw new IOException("Invalid centimorgan length "+length);
            rows++;
            if (length<minimum) {belowMinimum++;return;}
            int bin=(int)(2*length);
            if (bin<1 || bin>40) {outOfRange++;return;}
            bins[bin-1]++;
            kept++;
        }
    }

    static void write(Map<String,String> opts,List<Arm> arms,Path output,Map<String,Object> manifest,List<String> warnings) throws IOException {
        if (opts.containsKey("segments")==opts.containsKey("ibd-file")) throw new IOException("Choose exactly one --segments or --ibd-file");
        double minimum=number(opts,"min-cm",0);
        if (minimum<0) throw new IOException("--min-cm must be nonnegative");
        var hashes=new LinkedHashMap<String,String>();
        var counts=new LinkedHashMap<Arm,Counts>();
        for (Arm arm : arms) counts.put(arm,new Counts());
        if (opts.containsKey("segments")) {
            if (opts.containsKey("hbd-file") || opts.containsKey("outside") || opts.containsKey("keep")) throw new IOException("--hbd-file, --outside and --keep require --ibd-file");
            fromFolder(opts,counts,hashes,minimum,warnings);
        } else {
            if (opts.containsKey("cm-column") || opts.containsKey("include-hbd") || opts.containsKey("missing-regions"))
                throw new IOException("--cm-column, --include-hbd and --missing-regions require --segments");
            String outside=opts.getOrDefault("outside","skip");
            if (!Set.of("skip","error").contains(outside)) throw new IOException("--outside must be skip or error");
            var byChrom=HapNeRegions.byChromosome(arms);
            Path first=HapNeCli.file(required(opts,"ibd-file"));
            Set<String> keep=null;
            if (opts.containsKey("keep")) {
                Path file=HapNeCli.file(required(opts,"keep"));
                keep=HapNeVcf.readKeep(file);
                if (keep.isEmpty()) throw new IOException("The selected population has no IIDs");
                hashes.put("keep",hash(file));manifest.put("selected_diploid_samples",keep.size());
            }
            long[] filtered={0};
            long discarded=fromGenome(first,counts,byChrom,minimum,outside,hashes,keep,filtered);
            if (opts.containsKey("hbd-file")) {
                Path hbd=HapNeCli.file(required(opts,"hbd-file"));
                if (Files.isSameFile(first,hbd)) throw new IOException("IBD and HBD paths name the same input");
                discarded+=fromGenome(hbd,counts,byChrom,minimum,outside,hashes,keep,filtered);
            }
            manifest.put("outside_arm_segments",discarded);
            manifest.put("outside_selected_population",filtered[0]);
            if (discarded>0) warnings.add(discarded+" segments fall outside or span the published arms. They were omitted. To detect within arms, run split-vcf before calling IBD.");
        }
        manifest.put("segment_input_sha256",hashes);
        manifest.put("minimum_reported_cm",minimum);
        Path hist=Files.createDirectory(output.resolve("HIST"));
        long total=0,below=0,truncated=0;
        try (var summary=Files.newBufferedWriter(output.resolve("arm-counts.tsv"))) {
            summary.write("arm\tinput_segments\tbelow_minimum\toutside_bin_range\tretained\n");
            for (Arm arm : arms) {
                Counts c=counts.get(arm);
                total+=c.kept;below+=c.belowMinimum;truncated+=c.outOfRange;
                try (var w=Files.newBufferedWriter(hist.resolve(arm.name()+".ibd.hist"))) {
                    for (int i=1;i<=40;i++)
                        w.write((i/200.0)+"\t"+((i+1)/200.0)+"\t"+c.bins[i-1]+"\n");
                }
                summary.write(arm.name()+"\t"+c.rows+"\t"+c.belowMinimum+"\t"+c.outOfRange+"\t"+c.kept+"\n");
            }
        }
        manifest.put("retained_segments",total);
        manifest.put("below_minimum",below);
        manifest.put("outside_histogram_range",truncated);
        if (total==0) warnings.add("All 39 histograms contain zero counts. Verify inputs, units and thresholds before fitting.");
        if (truncated>0) warnings.add(truncated+" eligible segments fall outside the published 0.5 to <20.5 cM bins and do not contribute to the histograms.");
    }

    private static void fromFolder(Map<String,String> opts,Map<Arm,Counts> counts,Map<String,String> hashes,double min,List<String> warnings) throws IOException {
        Path dir=Path.of(required(opts,"segments"));
        if (!Files.exists(dir)) throw new NoSuchFileException(dir.toString());
        if (!Files.isDirectory(dir)) throw new IOException("--segments must name a directory");
        int column=integer(opts,"cm-column",8,1,10000);
        boolean includeHbd=bool(opts,"include-hbd",false);
        String missing=opts.getOrDefault("missing-regions","error");
        if (!Set.of("empty","error").contains(missing)) throw new IOException("--missing-regions must be empty or error");
        List<Path> files;
        try (var paths=Files.list(dir)) {files=paths.filter(Files::isRegularFile).sorted().toList();}
        var empty=new ArrayList<String>();
        for (var item : counts.entrySet()) {
            String name=item.getKey().name();
            int sources=0;
            for (Path path : files) {
                String filename=path.getFileName().toString();
                if (!filename.startsWith(name) || !(filename.endsWith(".ibd.gz") || includeHbd && filename.endsWith(".hbd.gz"))) continue;
                sources++;
                hashes.put(filename,hash(path));
                try (var in=IbdSegments.reader(path)) {
                    long row=0;
                    for (String line; (line=in.readLine())!=null;) {
                        row++;
                        String[] f=line.split("\t",column+1);
                        if (f.length<column) throw new IOException(filename+" row "+row+" lacks length column "+column);
                        item.getValue().add(length(f[column-1],filename,row),min);
                    }
                }
            }
            if (sources==0) empty.add(name);
        }
        if (!empty.isEmpty()) {
            if (missing.equals("error")) throw new NoSuchFileException("per-arm files for "+empty.get(0)+" ("+empty.size()+" arms missing). Supply the arm files or explicitly use --missing-regions empty for partial-panel review");
            warnings.add("Wrote empty histograms for "+empty.size()+" arms without matching source files: "+String.join(", ",empty)+". These arms have unknown coverage.");
        }
    }

    private static double length(String value,String source,long row) throws IOException {
        try {
            double result=Double.parseDouble(value);
            if (!Double.isFinite(result) || result<0) throw new NumberFormatException();
            return result;
        } catch (NumberFormatException invalid) {
            throw new IOException("Invalid cM length in "+source+" row "+row,invalid);
        }
    }

    private static long fromGenome(Path path,Map<Arm,Counts> counts,Map<Integer,List<Arm>> arms,double min,String outside,Map<String,String> hashes,Set<String> keep,long[] filtered) throws IOException {
        hashes.put(path.toString(),hash(path));
        long discarded=0;
        try (var in=IbdSegments.reader(path)) {
            long row=0;
            for (String line; (line=in.readLine())!=null;) {
                row++;
                String[] f=line.split("\t",-1);
                if (f.length!=8) throw new IOException("Expected eight tab-separated hap-IBD fields at row "+row+" in "+path);
                IbdSegments.validatePair(f);
                if (keep!=null && (!keep.contains(f[0]) || !keep.contains(f[2]))) {filtered[0]++;continue;}
                int chr=HapNeRegions.autosome(f[4]);
                int start=Integer.parseInt(f[5]),end=Integer.parseInt(f[6]);
                Arm arm=null;
                for (Arm candidate : arms.getOrDefault(chr,List.of())) if (candidate.contains(start,end)) {arm=candidate;break;}
                if (arm==null) {
                    if (outside.equals("error")) throw new IOException("Segment outside a single published arm at "+f[4]+":"+start+"-"+end);
                    discarded++;
                } else counts.get(arm).add(length(f[7],path.toString(),row),min);
            }
        }
        return discarded;
    }
}
