/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import org.jlinalg.spatial.CellProfilerIntensity;

/** The 15 Intensity-category columns from CellProfiler MeasureObjectIntensity on supplied 2D labels. */
final class CellProfilerMeasureCli {
    private CellProfilerMeasureCli() { }
    private static final Set<String> KEYS=Set.of("labels","image","image-name","channels","label-plane","image-plane",
            "mask","mask-plane","divisor","out");
    private static final String HELP="""
        cellprofiler measure --labels LABELS.tif --image SIGNAL.tif --out NEW_DIR
            [--image-name Signal] [--label-plane 1] [--image-plane 1] [--divisor auto|NUMBER]
            [--mask ROI.tif] [--mask-plane 1]
        cellprofiler measure --labels LABELS.tif --channels CHANNELS.tsv --out NEW_DIR [--mask ROI.tif]

        Input is single-band grayscale TIFF. Use one-based TIFF page numbers, zero for background labels
        and positive integers for object IDs. Each signal represents a 2D image aligned to the labels.
        The channel TSV header is image_name, image, plane, divisor (tab-separated). Relative paths are
        resolved beside the TSV. Automatic scaling follows the CellProfiler image dtype. Use divisor 1
        for an image already in the desired units. Match the acquisition metadata's scale when needed.

        The output table results/objects.tsv contains 15 CellProfiler Intensity features per image,
        object IDs, and counts of measured object and boundary pixels. Inspect WARNINGS.md for nonfinite
        measurements, excluded pixels or cropped inputs. No Python or CellProfiler installation is needed.
        """;
    private record Channel(String name,Path path,int page,String divisor) { }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.equals(args,new String[]{"measure","--help"})) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),KEYS);
            String dest=FollowupSupport.required(opts,"out");
            int[] status={2};
            FollowupSupport.externalTransaction(Map.of("out",dest),"cellprofiler-measure",(stage,manifest)->{
                var warnings=new ArrayList<String>();
                Path work=Files.createTempDirectory(stage,".measure-");
                try {
                    compute(opts,work,manifest,warnings);
                    Files.move(work.resolve("results"),stage.resolve("results"));
                    status[0]=0;
                } catch (NoSuchFileException missing) {
                    status[0]=3;
                    warnings.add("SKIP3. Supply a readable TIFF or channel table: "+missing.getMessage());
                } catch (IOException | RuntimeException failure) {
                    warnings.add("FAIL2. "+failure.getMessage()+" Check the label image, signal planes and channel table. Retry with a new output directory.");
                } finally {PredictDbTraining.remove(work);}
                manifest.put("options",opts);
                manifest.put("analysis_status",status[0]==3?"skipped":status[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings");
                if (!warnings.isEmpty()) {Files.write(stage.resolve("WARNINGS.md"),warnings);warnings.forEach(err::println);}
            });
            if (status[0]==0) out.println("Wrote "+Path.of(dest,"results","objects.tsv"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. "+failure.getMessage()+" See cellprofiler measure --help and use a fresh output directory.");
            return 2;
        }
    }

    private static final class Inputs {
        private final Map<Path,BasicFileAttributes> files=new LinkedHashMap<>();
        private final Map<String,String> hashes=new LinkedHashMap<>();
        Path add(Path p) throws IOException {
            Path path=p.toAbsolutePath().normalize();
            if (!files.containsKey(path)) {
                if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new NoSuchFileException(path.toString());
                files.put(path,Files.readAttributes(path,BasicFileAttributes.class));
                hashes.put(path.toString(),FollowupSupport.hash(path));
            }
            return path;
        }
        void verify() throws IOException {
            for (var entry:files.entrySet()) {
                var first=entry.getValue();
                var now=Files.readAttributes(entry.getKey(),BasicFileAttributes.class);
                if (first.size()!=now.size() || !first.lastModifiedTime().equals(now.lastModifiedTime()) || !Objects.equals(first.fileKey(),now.fileKey()))
                    throw new IOException("Input changed during measurement: "+entry.getKey());
            }
        }
    }

    private static List<Channel> channels(Map<String,String> opts,Inputs inputs) throws IOException {
        if (!opts.containsKey("channels"))
            return List.of(new Channel(name(opts.getOrDefault("image-name","Signal")),inputs.add(Path.of(FollowupSupport.required(opts,"image"))),
                    FollowupSupport.integer(opts,"image-plane",1,1,Integer.MAX_VALUE),opts.getOrDefault("divisor","auto")));
        if (opts.containsKey("image") || opts.containsKey("image-name") || opts.containsKey("image-plane") || opts.containsKey("divisor"))
            throw new IOException("Choose --channels or the single --image options");
        Path table=inputs.add(Path.of(FollowupSupport.required(opts,"channels")));
        var result=new ArrayList<Channel>();
        var names=new HashSet<String>();
        try (var reader=Files.newBufferedReader(table)) {
            if (!"image_name\timage\tplane\tdivisor".equals(reader.readLine())) throw new IOException("Expected TSV header: image_name, image, plane, divisor");
            String line;
            while ((line=reader.readLine())!=null) {
                String[] cells=line.split("\t",-1);
                if (cells.length!=4 || cells[1].isBlank()) throw new IOException("Invalid channel row "+(result.size()+2));
                String channel=name(cells[0]);
                if (!names.add(channel)) throw new IOException("Repeated channel name "+channel);
                result.add(new Channel(channel,inputs.add(table.getParent().resolve(cells[1])),Integer.parseInt(cells[2]),cells[3]));
            }
        }
        if (result.isEmpty()) throw new IOException("Channel table is empty");
        return result;
    }

    private static String name(String n) throws IOException {
        if (n.isBlank() || n.chars().anyMatch(Character::isISOControl)) throw new IOException("Use a nonblank channel name without control characters");
        return n;
    }

    private static void compute(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var inputs=new Inputs();
        var labelImage=CellProfilerTiff.read(inputs.add(Path.of(FollowupSupport.required(opts,"labels"))),
                FollowupSupport.integer(opts,"label-plane",1,1,Integer.MAX_VALUE));
        int[] labels=labelImage.labels();
        var requested=channels(opts,inputs);
        if (opts.containsKey("mask-plane") && !opts.containsKey("mask")) throw new IOException("--mask-plane requires --mask");
        var roi=opts.containsKey("mask")?CellProfilerTiff.read(inputs.add(Path.of(opts.get("mask"))),
                FollowupSupport.integer(opts,"mask-plane",1,1,Integer.MAX_VALUE)):null;
        boolean[] mask=roi==null?null:roi.mask();
        var measurements=new ArrayList<CellProfilerIntensity.Result>();
        var summaries=new ArrayList<Map<String,Object>>();
        int maximum=0;
        for (var channel:requested) {
            var image=CellProfilerTiff.read(channel.path,channel.page);
            if (roi!=null && (roi.width()!=image.width() || roi.height()!=image.height())) throw new IOException("ROI dimensions differ from "+channel.name);
            if (labels.length!=image.width()*(long)image.height() || labelImage.width()!=image.width())
                warnings.add("WARNING. "+channel.name+" uses the top-left common extent of the label and signal images, as in CellProfiler. Verify pixel alignment.");
            var result=CellProfilerIntensity.measure(labels,labelImage.width(),labelImage.height(),image.intensity(channel.divisor),
                    image.width(),image.height(),mask);
            measurements.add(result);
            maximum=result.maximumLabel();
            long nonfinite=result.objects().values().stream().filter(r->Arrays.stream(r.values()).anyMatch(v->!Double.isFinite(v))).count();
            long excluded=result.objects().values().stream().filter(r->r.pixels()==0).count();
            if (excluded>0) warnings.add("WARNING. The image extent or ROI excludes all pixels for "+excluded+" labeled object(s) in "+channel.name+". Verify the mask and image alignment.");
            if (nonfinite>0) warnings.add("WARNING. "+channel.name+" has "+nonfinite+" object(s) with nonfinite measurements, including masked, edge-free or zero-mass cases. Inspect pixel counts and the input signal. Results preserve NaN and Infinity.");
            summaries.add(Map.of("name",channel.name,"image",channel.path.toString(),"plane",channel.page,"divisor",channel.divisor,
                    "width",image.width(),"height",image.height(),"tiff_bits",image.bits(),"tiff_sample_format",image.format(),
                    "nonfinite_labeled_pixels",result.nonfinitePixels(),"objects_with_nonfinite_features",nonfinite));
        }
        Path results=Files.createDirectory(work.resolve("results"));
        try (var writer=Files.newBufferedWriter(results.resolve("objects.tsv"))) {
            var header=new ArrayList<String>();
            header.add("ObjectNumber");
            for (var channel:requested) {
                header.add("Pixels_"+channel.name);header.add("EdgePixels_"+channel.name);
                for (var feature:CellProfilerIntensity.FEATURES) header.add("Intensity_"+feature+"_"+channel.name);
            }
            FollowupSupport.row(writer,header.toArray(String[]::new));
            for (long number=1;number<=maximum;number++) {
                writer.write(Long.toString(number));
                for (var result:measurements) {
                    var row=result.objects().get((int)number);
                    writer.write("\t"+(row==null?0:row.pixels())+"\t"+(row==null?0:row.edgePixels()));
                    for (int j=0;j<CellProfilerIntensity.FEATURES.size();j++) {writer.write('\t');writer.write(row==null?"0.0":Double.toString(row.values()[j]));}
                }
                writer.newLine();
            }
        }
        inputs.verify();
        manifest.put("input_sha256",inputs.hashes);
        int present=measurements.get(0).objects().size();
        if (maximum>present) warnings.add("WARNING. The labels contain "+(maximum-present)+" unused object number(s). Their rows are zero-filled as in the original object container. Check labels before counting cells.");
        var stats=Map.of("method","CellProfiler 4.2.x MeasureObjectIntensity, 2D Intensity category",
                "labels_present",present,"maximum_label",maximum,"missing_object_ids",maximum-present,
                "label_width",labelImage.width(),"label_height",labelImage.height(),"channels",summaries);
        Files.writeString(results.resolve("summary.json"),RegenieRuntime.json(stats)+"\n");
    }
}
