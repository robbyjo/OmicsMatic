/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P018 longitudinal ROI comparison. Candidate selection follows ROIMatchPub's ordered passes. */
final class RoiMatchPubCli {
    private RoiMatchPubCli() {}
    static final String HELP = """
            roimatchpub match --sessions TSV --transform affine|projective|registered
              [--controls TSV] --threshold FRACTION [--decisions TSV] --out NEW
              sessions: session, mask (integer single-channel PNG or TIFF, zero is background).
              The first session is fixed. Use registered for aligned masks of equal size.
              controls: session, moving_x, moving_y, fixed_x, fixed_y in one-based pixel centers.
              Review candidates.tsv against the overlays and original images before accepting tracks.
              decisions: copy candidates.tsv and set each decision to accept or reject.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("match")) throw new IllegalArgumentException("Expected match");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("sessions","transform","controls","threshold","decisions","out"));
            return VariantScoreAnalysis.execute("roimatchpub","match",opts,out,err,
                    (dir,manifest,warnings) -> match(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See roimatchpub --help.");
            return 2;
        }
    }

    private record Mask(String name, int width, int height, int[] pixels, Map<Integer,Integer> sizes) {
        static Mask read(String name, Path path, Mask fixed, String mode, RoiMatchTransform fit,
                Map<String,String> hashes) throws IOException {
            Pin pin = Pin.read(path);
            BufferedImage image;
            try (var stream = ImageIO.createImageInputStream(path.toFile())) {
                var readers = ImageIO.getImageReaders(stream);
                if (!readers.hasNext()) throw new IOException("Supply a PNG or TIFF label mask for " + name);
                var reader = readers.next();
                try {
                    reader.setInput(stream);
                    if (!Set.of("png","tiff","tif").contains(reader.getFormatName().toLowerCase(Locale.ROOT))
                            || reader.getNumImages(true) != 1)
                        throw new IOException("Expected one PNG or TIFF plane per session");
                    image = reader.read(0);
                } finally { reader.dispose(); }
            }
            pin.check();
            hashes.put(name,pin.sha256());
            var raster = image.getRaster();
            if (raster.getNumBands() != 1 || raster.getSampleModel().getSampleSize(0) > 16
                    || image.getColorModel() instanceof java.awt.image.IndexColorModel)
                throw new IOException("Use an unsigned 8- or 16-bit grayscale label mask for " + name);
            int w = image.getWidth(), h = image.getHeight();
            int[] pixels = raster.getSamples(0,0,w,h,0,(int[])null);
            if (fixed != null) {
                if (!mode.equals("registered")) pixels = fit.register(pixels,w,h,fixed.width,fixed.height);
                else if (w != fixed.width || h != fixed.height)
                    throw new IOException("Registered masks must use the same grid");
                w = fixed.width;
                h = fixed.height;
            }
            var sizes = new TreeMap<Integer,Integer>();
            for (int id : pixels) if (id != 0) sizes.merge(id,1,Integer::sum);
            return new Mask(name,w,h,pixels,sizes);
        }

        void overlay(Mask fixed, Path path) throws IOException {
            var image = new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
            for (int i = 0; i < pixels.length; ++i) {
                int c = fixed.pixels[i] == 0 ? 0 : 0xff00ff;
                if (pixels[i] != 0) c |= 0x00ff00;
                image.setRGB(i%width,i/width,c);
            }
            if (!ImageIO.write(image,"png",path.toFile())) throw new IOException("PNG writer unavailable");
        }
    }

    private static double coordinate(CSVRecord row, String col) throws IOException {
        return number(field(row,col), col);
    }

    private static Map<String,List<RoiMatchTransform.Point>> controls(Map<String,String> opts, String mode,
            Map<String,Object> manifest) throws IOException {
        var result = new HashMap<String,List<RoiMatchTransform.Point>>();
        if (mode.equals("registered")) {
            if (opts.containsKey("controls")) throw new IOException("Omit --controls for registered masks");
            return result;
        }
        var pin = input(opts,"controls");
        try (var table = open(pin.path(),"session","moving_x","moving_y","fixed_x","fixed_y")) {
            for (var r : table) result.computeIfAbsent(field(r,"session"),k -> new ArrayList<>())
                    .add(new RoiMatchTransform.Point(coordinate(r,"moving_x"),coordinate(r,"moving_y"),
                            coordinate(r,"fixed_x"),coordinate(r,"fixed_y")));
        }
        pin.check();
        manifest.put("controls_sha256",pin.sha256());
        return result;
    }

    private static List<Mask> register(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            String mode, List<String> warnings) throws IOException {
        var controls = controls(opts,mode,manifest);
        var sessions = input(opts,"sessions");
        var hashes = new LinkedHashMap<String,String>();
        List<Mask> masks = new ArrayList<>();
        try (var table = open(sessions.path(),"session","mask");
                var t = VariantScoreAnalysis.output(dir,"transforms.tsv","session","control_pairs",
                        "rms_pixels","h11","h12","h13","h21","h22","h23","h31","h32","h33","overlay")) {
            for (var r : table) {
                String name = field(r,"session");
                if (hashes.containsKey(name)) throw new IOException("Repeated session " + name);
                var fixed = masks.isEmpty() ? null : masks.get(0);
                var pairs = fixed == null ? null : controls.remove(name);
                if (pairs == null) pairs = List.of();
                var fit = RoiMatchTransform.fit(fixed == null ? "registered" : mode, pairs);
                var path = sessions.path().getParent().resolve(field(r,"mask")).normalize();
                var mask = Mask.read(name,path,fixed,mode,fit,hashes);
                masks.add(mask);
                var plane = new BufferedImage(mask.width,mask.height,BufferedImage.TYPE_USHORT_GRAY);
                plane.getRaster().setSamples(0,0,mask.width,mask.height,0,mask.pixels);
                if (!ImageIO.write(plane,"png",dir.resolve("labels-"+masks.size()+".png").toFile()))
                    throw new IOException("PNG writer unavailable");
                if (mask.sizes.isEmpty()) warnings.add("No foreground in " + name + ". Check registration and label values.");
                String overlay = "";
                if (fixed != null) {
                    overlay = "overlay-" + masks.size() + ".png";
                    mask.overlay(fixed,dir.resolve(overlay));
                }
                var row = new ArrayList<Object>(List.of(name,pairs.size(),fit.rms));
                for (double[] v : fit.forward.getData()) for (double x : v) row.add(x);
                row.add(overlay);
                t.printRecord(row.toArray());
            }
        }
        sessions.check();
        if (!controls.isEmpty()) throw new IOException("Unexpected controls for fixed or unknown session " + controls.keySet());
        if (masks.size()<2) throw new IOException("Supply at least two sessions");
        manifest.put("sessions_sha256",sessions.sha256());
        manifest.put("mask_sha256",hashes);
        return masks;
    }

    /** Count background in the mode, then divide by the larger ROI size. MATLAB resolves ties by minimum. */
    private static Map<Integer,Integer> compare(Mask a, Mask b, double threshold,
            VariantScoreAnalysis.TableWriter audit) throws IOException {
        var counts = new HashMap<Integer,Map<Integer,Integer>>();
        for (int i=0; i<a.pixels.length; ++i)
            if (a.pixels[i] != 0) counts.computeIfAbsent(a.pixels[i], k -> new TreeMap<>())
                    .merge(b.pixels[i],1,Integer::sum);
        var passed = new HashMap<Integer,Integer>();
        for (var cell : a.sizes.entrySet()) {
            int id = cell.getKey(), mode = 0, n = 0;
            for (var hit : counts.get(id).entrySet()) {
                if (hit.getValue() > n) {
                    n = hit.getValue();
                    mode = hit.getKey();
                }
            }
            int size = b.sizes.getOrDefault(mode,0);
            double overlap = mode == 0 ? 0 : n / (double)Math.max(cell.getValue(),size);
            boolean pass = mode != 0 && overlap >= threshold;
            if (pass) passed.put(id,mode);
            audit.printRecord(a.name,id,b.name,mode,cell.getValue(),size,n,overlap,pass);
        }
        return passed;
    }

    private static List<int[]> candidates(List<Mask> masks, double threshold, Path dir) throws IOException {
        var claimed = new ArrayList<Set<Integer>>();
        for (Mask mask : masks) claimed.add(new HashSet<>());
        var list = new ArrayList<int[]>();
        try (var audit = VariantScoreAnalysis.output(dir,"overlaps.tsv","from","roi","to","mode",
                "source_pixels","target_pixels","mode_pixels","overlap","passes")) {
            for (int s=0; s<masks.size(); ++s) {
                Mask source = masks.get(s);
                var pairs = new ArrayList<Map<Integer,Integer>>();
                for (Mask target : masks)
                    pairs.add(source == target ? Map.of() : compare(source,target,threshold,audit));
                // First available complete tuple wins, using session order and ascending labels.
                for (int id : source.sizes.keySet()) {
                    int[] tuple = new int[masks.size()];
                    boolean valid = true;
                    for (int j=0; j<tuple.length; j++) {
                        tuple[j] = s==j ? id : pairs.get(j).getOrDefault(id,0);
                        if (tuple[j] == 0 || claimed.get(j).contains(tuple[j])) {
                            valid = false;
                            break;
                        }
                    }
                    if (valid) {
                        list.add(tuple);
                        for (int j=0; j<tuple.length; j++) claimed.get(j).add(tuple[j]);
                    }
                }
            }
        }
        return list;
    }

    private static void match(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        String mode = FollowupSupport.required(opts,"transform");
        if (!Set.of("affine","projective","registered").contains(mode))
            throw new IOException("Choose affine, projective or registered");
        double threshold = number(FollowupSupport.required(opts,"threshold"),"threshold");
        if (threshold < 0 || threshold > 1) throw new IOException("Set --threshold in [0,1]");
        var masks = register(opts,dir,manifest,mode,warnings);
        var matches = candidates(masks,threshold,dir);
        var header = new ArrayList<String>();
        for (Mask m : masks) header.add("roi_" + m.name);
        header.add("decision");
        String[] names = header.toArray(String[]::new);
        int accepted = 0;
        try (var rows = VariantScoreAnalysis.output(dir,"candidates.tsv",names);
                var locations = VariantScoreAnalysis.output(dir,"locations.tsv",
                        "session","roi","pixels","center_x","center_y")) {
            for (Mask m : masks) {
                var sums = new HashMap<Integer,long[]>();
                for (int i=0; i<m.pixels.length; i++) if (m.pixels[i] != 0) {
                    long[] xy = sums.computeIfAbsent(m.pixels[i],k -> new long[2]);
                    xy[0] += i%m.width+1;
                    xy[1] += i/m.width+1;
                }
                for (var cell : m.sizes.entrySet()) {
                    long[] xy = sums.get(cell.getKey());
                    double size = cell.getValue();
                    locations.printRecord(m.name,cell.getKey(),cell.getValue(),xy[0]/size,xy[1]/size);
                }
            }
            for (int[] ids : matches) {
                Object[] cells = new Object[ids.length+1];
                for (int k=0; k<ids.length; k++) cells[k] = ids[k];
                cells[ids.length] = "pending";
                rows.printRecord(cells);
            }
        }
        if (matches.isEmpty()) warnings.add("No complete matches. Check registration, label masks and threshold.");
        if (opts.containsKey("decisions")) {
            var pin = input(opts,"decisions");
            try (var reviewed = open(pin.path(),names);
                    var verified = VariantScoreAnalysis.output(dir,"accepted.tsv",names)) {
                if (!reviewed.getHeaderNames().equals(header))
                    throw new IOException("Use the original candidate columns in session order");
                int i = 0;
                for (var row : reviewed) {
                    if (i >= matches.size()) throw new IOException("Extra decision row");
                    int[] ids = matches.get(i++);
                    for (int j=0; j<ids.length; ++j)
                        if (!Integer.toString(ids[j]).equals(row.get(j)))
                            throw new IOException("ROI labels changed at candidate " + i);
                    switch (field(row,"decision")) {
                        case "accept" -> { verified.printRecord(row.toList().toArray()); accepted++; }
                        case "reject" -> { }
                        default -> throw new IOException("Review candidate " + i + " and set accept or reject");
                    }
                }
                if (i != matches.size()) throw new IOException("Missing review rows");
            }
            pin.check();
            manifest.put("decisions_sha256",pin.sha256());
            manifest.put("accepted",accepted);
        } else if (!matches.isEmpty()) {
            warnings.add("Candidates require visual review. Compare overlays and original images. Set each "
                    + "decision to accept or reject in a copy of candidates.tsv and rerun with --decisions.");
        }
        manifest.put("candidates",matches.size());
    }
}
