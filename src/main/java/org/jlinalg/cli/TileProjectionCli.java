/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Rectangle;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import javax.imageio.ImageIO;
import javax.imageio.ImageReader;
import javax.imageio.plugins.tiff.TIFFDirectory;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R021. Coordinate-based tile fusion and maximum intensity projection per cycle and channel. */
final class TileProjectionCli {
    private TileProjectionCli() {}
    private static final String HELP = """
            tile-projection stitch --input tiles.tsv --spacing-um X,Y,Z --out NEW
              [--expected design.tsv] [--overlap max|mean] [--order stitch-first|project-first]
              [--allow-gaps true|false] [--snap true|false]
              TSV columns cycle, channel, tile, x_um, y_um, path. Use one unsigned 8/16-bit
              grayscale TIFF stack per tile, or add a one-based z column for separate files.
              Coordinates give top-left pixel centers in micrometres. Default overlap is max.
              Expected design columns cycle, channel, depth, tiles. Writes one calibrated
              OME-TIFF per cycle and channel, a coverage image, source hashes and index.
              SKIP3 missing file. FAIL2 invalid data. See docs/literature/tile-projection.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!"stitch".equals(args[0])) throw new IllegalArgumentException("Choose stitch");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","spacing-um","expected","overlap","order","snap","allow-gaps","out"));
            return VariantScoreAnalysis.execute("tile-projection","stitch",opt,out,err,
                    (dir,m,w)->execute(opt,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See tile-projection --help.");
            return 2;
        }
    }

    record Spacing(double x, double y, double z) {}
    record Key(String cycle, String channel) {}
    record Position(double x, double y, int width, int height) {}
    record Source(Pin file, int pages, int width, int height, int bits) {}
    record Plane(Source source, int page) {}
    record Acquisition(Map<String,TreeMap<Integer,Plane>> tiles, int bits) {}
    record Design(int depth, int tiles) {}
    record Footprint(String tile, int x, int y, int width, int height) {}
    record Grid(List<Footprint> tiles, double x, double y, int width, int height, Spacing spacing) {}
    record Coverage(long empty, long overlap, int max) {}

    private static void execute(Map<String,String> opt, Path dir, Map<String,Object> m, List<String> warnings)
            throws Exception {
        Pin input=input(opt,"input");
        Spacing spacing=spacing(FollowupSupport.required(opt,"spacing-um"));
        boolean snap=FollowupSupport.bool(opt,"snap",false), gaps=FollowupSupport.bool(opt,"allow-gaps",false);
        String overlap=opt.getOrDefault("overlap","max"), order=opt.getOrDefault("order","stitch-first");
        if (!Set.of("max","mean").contains(overlap) || !Set.of("stitch-first","project-first").contains(order))
            throw new IOException("Choose --overlap max|mean and --order stitch-first|project-first");
        Map<Key,Acquisition> groups=new LinkedHashMap<>();
        Map<String,Position> poses=new LinkedHashMap<>();
        Map<Path,Source> sources=new LinkedHashMap<>();
        load(input.path(),groups,poses,sources,dir);
        Map<Key,Design> plan;
        if (opt.containsKey("expected")) {
            Pin expected=input(opt,"expected");
            plan=design(expected.path());
            m.put("expected_sha256",expected.sha256());
            expected.check();
        } else {
            plan=infer(groups,poses.size());
            warnings.add("Inferred the cycle, channel, depth and tile inventory. Supply --expected to detect "
                    + "an entirely absent cycle, channel, tile or terminal Z plane.");
        }
        validate(groups,poses.keySet(),plan);
        Grid grid=place(poses,spacing,snap,dir);
        checkExtent(grid,groups.values(),dir,gaps);
        Coverage coverage=coverage(grid,dir,gaps);
        if (coverage.empty>0) {
            warnings.add("Coverage is zero at "+coverage.empty+" pixels. Exclude those pixels using coverage.ome.tif.");
        }
        if (snap) warnings.add("Tile origins were snapped to the nearest pixel relative to the minimum X and Y. Review layout.tsv for offsets.");
        m.put("spacing_xyz_um",List.of(spacing.x,spacing.y,spacing.z));
        m.put("origin_xy_um",List.of(grid.x,grid.y));
        m.put("dimensions_xy",List.of(grid.width,grid.height));
        m.put("overlap",overlap);
        m.put("order",order);
        m.put("empty_pixels",coverage.empty);
        m.put("overlap_pixels",coverage.overlap);
        m.put("maximum_coverage",coverage.max);
        m.put("projections",groups.size());
        try (var index=output(dir,"projections.tsv","cycle","channel","file","bits","depth","tiles","width","height",
                "origin_x_um","origin_y_um","spacing_x_um","spacing_y_um","step_z_um","overlap","order")) {
            int sequence=0;
            for (var entry : plan.entrySet()) {
                Key key=entry.getKey();
                Acquisition images=groups.get(key);
                String filename=String.format(Locale.ROOT,"projection-%04d.ome.tif",++sequence);
                int depth=entry.getValue().depth;
                project(dir.resolve(filename),grid,key,images,depth,overlap.equals("mean"),order.equals("project-first"));
                index.printRecord(key.cycle,key.channel,filename,images.bits,depth,grid.tiles.size(),grid.width,grid.height,
                        grid.x,grid.y,spacing.x,spacing.y,spacing.z,overlap,order);
            }
        }
        for (var source : sources.values()) source.file.check();
        input.check();
        if (coverage.overlap>0) warnings.add("Used "+overlap+" overlap and "+order+" processing at "+coverage.overlap
                +" shared pixels per projection. Confirm these choices for your acquisition.");
    }

    static Spacing spacing(String text) throws IOException {
        String[] f=text.split(",",-1);
        if (f.length!=3) throw new IOException("Supply --spacing-um X,Y,Z");
        Spacing s=new Spacing(number(f[0],"X spacing"),number(f[1],"Y spacing"),number(f[2],"Z step"));
        if (s.x<=0 || s.y<=0 || s.z<=0) throw new IOException("Pixel sizes and Z step must be positive");
        return s;
    }

    private static String id(CSVRecord r, String key) throws IOException {
        String s=field(r,key);
        if (!s.equals(s.strip()) || !s.matches("[A-Za-z0-9][A-Za-z0-9 _.+-]{0,95}"))
            throw new IOException("Check "+key+" identifier on row "+r.getRecordNumber());
        return s;
    }

    private static Key key(CSVRecord r) throws IOException {
        return new Key(id(r,"cycle"),id(r,"channel"));
    }

    private static void load(Path manifest, Map<Key,Acquisition> groups, Map<String,Position> poses,
                             Map<Path,Source> sources, Path dir) throws IOException {
        try (var rows=open(manifest,"cycle","channel","tile","x_um","y_um","path");
             var log=output(dir,"sources.tsv","cycle","channel","tile","first_z","pages","path","sha256")) {
            boolean split=rows.getHeaderNames().contains("z");
            for (CSVRecord row : rows) {
                Key key=key(row);
                String tile=id(row,"tile");
                int start=split ? positive(field(row,"z"),"z") : 1;
                Path file=manifest.getParent().resolve(field(row,"path")).toAbsolutePath().normalize();
                if (sources.containsKey(file)) throw new IOException("Repeated source path "+file);
                Source source=inspect(Pin.read(file));
                sources.put(file,source);
                if (split && source.pages!=1) throw new IOException("Use one TIFF plane per row when z is present");
                Position pos=new Position(number(field(row,"x_um"),"x_um"),number(field(row,"y_um"),"y_um"),
                        source.width,source.height);
                if (!pos.equals(poses.computeIfAbsent(tile,t->pos)))
                    throw new IOException("Inconsistent position or dimensions for tile "+tile);
                var group=groups.computeIfAbsent(key,k->new Acquisition(new LinkedHashMap<>(),source.bits));
                if (group.bits!=source.bits) throw new IOException("Mixed sample bit depths within "+key);
                var planes=group.tiles.computeIfAbsent(tile,t->new TreeMap<>());
                for (int page=0; page<source.pages; page++)
                    if (planes.put(start+page,new Plane(source,page))!=null)
                        throw new IOException("Duplicate "+key+" tile "+tile+" z="+(start+page));
                log.printRecord(key.cycle,key.channel,tile,start,source.pages,field(row,"path"),source.file.sha256());
            }
        }
        if (groups.isEmpty()) throw new IOException("Empty acquisition manifest");
    }

    private static Map<Key,Design> design(Path path) throws IOException {
        Map<Key,Design> plan=new LinkedHashMap<>();
        try (var rows=open(path,"cycle","channel","depth","tiles")) {
            for (var r : rows) {
                var d=new Design(positive(field(r,"depth"),"depth"),positive(field(r,"tiles"),"tiles"));
                if (plan.put(key(r),d)!=null) throw new IOException("Duplicate expected cycle and channel "+key(r));
            }
        }
        return plan;
    }

    private static Map<Key,Design> infer(Map<Key,Acquisition> groups, int count) throws IOException {
        Set<String> cycles=new HashSet<>(), channels=new HashSet<>();
        int depth=0;
        for (var e : groups.entrySet()) {
            cycles.add(e.getKey().cycle);
            channels.add(e.getKey().channel);
            for (var stack : e.getValue().tiles.values()) depth=Math.max(depth,stack.lastKey());
        }
        if ((long)cycles.size()*channels.size()!=groups.size())
            throw new IOException("Missing cycle/channel combinations. Supply --expected for a nonrectangular acquisition");
        var plan=new LinkedHashMap<Key,Design>();
        for (Key k : groups.keySet()) plan.put(k,new Design(depth,count));
        return plan;
    }

    static void validate(Map<Key,Acquisition> groups, Set<String> ids, Map<Key,Design> plan) throws IOException {
        if (!groups.keySet().equals(plan.keySet())) throw new IOException("Observed and expected cycle/channel combinations differ");
        for (var e : groups.entrySet()) {
            Key k=e.getKey();
            var stacks=e.getValue().tiles;
            var d=plan.get(k);
            if (!stacks.keySet().equals(ids) || stacks.size()!=d.tiles)
                throw new IOException("Incomplete or inconsistent tile set in "+k);
            for (var stack : stacks.entrySet()) {
                var z=stack.getValue();
                if (z.size()!=d.depth || z.firstKey()!=1 || z.lastKey()!=d.depth)
                    throw new IOException("Expected Z=1.."+d.depth+" in "+k+" tile "+stack.getKey());
            }
        }
    }

    private static final Pattern EXTRA_AXES=Pattern.compile("(?m)(?:Size[CT]\\s*=\\s*[\"']|^(?:channels|frames)=)(\\d+)");
    private static int tag(TIFFDirectory tags,int n,int fallback) {
        return tags.containsTIFFField(n) ? tags.getTIFFField(n).getAsInt(0) : fallback;
    }
    private static ImageReader reader(javax.imageio.stream.ImageInputStream in, Path path) throws IOException {
        if (in==null) throw new IOException("Cannot open "+path);
        var list=ImageIO.getImageReaders(in);
        if (!list.hasNext()) throw new IOException("Expected grayscale TIFF "+path);
        var r=list.next();
        if (!Set.of("tif","tiff").contains(r.getFormatName().toLowerCase(Locale.ROOT))) {
            r.dispose();
            throw new IOException("Only TIFF inputs are supported");
        }
        r.setInput(in);
        return r;
    }

    static Source inspect(Pin pin) throws IOException {
        try (var in=ImageIO.createImageInputStream(pin.path().toFile())) {
            var r=reader(in,pin.path());
            try {
                int pages=r.getNumImages(true), w=r.getWidth(0), h=r.getHeight(0), bits=0;
                for (int page=0; page<pages; page++) {
                    var tags=TIFFDirectory.createFromMetadata(r.getImageMetadata(page));
                    if (page==0) bits=tag(tags,258,1);
                    if ((bits!=8 && bits!=16) || tag(tags,258,1)!=bits || tag(tags,262,-1)!=1
                            || tag(tags,277,1)!=1 || tag(tags,339,1)!=1 || tag(tags,274,1)!=1
                            || (tag(tags,254,0)&5)!=0 || tags.containsTIFFField(330)
                            || r.getWidth(page)!=w || r.getHeight(page)!=h)
                        throw new IOException("Require uniform full-resolution, top-left unsigned 8/16-bit BlackIsZero TIFF planes in "+pin.path());
                    if (tags.containsTIFFField(270)) {
                        String desc=tags.getTIFFField(270).getAsString(0);
                        var dims=EXTRA_AXES.matcher(desc);
                        while (dims.find()) if (Long.parseLong(dims.group(1))>1)
                            throw new IOException("Separate channels and time points before projection in "+pin.path());
                        var planes=Pattern.compile("(?m)^images=(\\d+)").matcher(desc);
                        if (planes.find() && Long.parseLong(planes.group(1))!=pages)
                            throw new IOException("TIFF directory count differs from ImageJ plane count in "+pin.path());
                    }
                }
                return new Source(pin,pages,w,h,bits);
            } finally { r.dispose(); }
        }
    }

    static int coordinate(double raw, double origin, double spacing, boolean snap) throws IOException {
        double px=(raw-origin)/spacing;
        if (!Double.isFinite(px) || px<0 || px>Integer.MAX_VALUE || (!snap && Math.abs(px-Math.rint(px))>1e-6))
            throw new IOException("Invalid or off-grid tile origin "+raw+". Verify spacing and units or enable --snap true");
        return (int)Math.round(px);
    }

    private static Grid place(Map<String,Position> poses,Spacing s,boolean snap,Path dir) throws IOException {
        double x=poses.values().stream().mapToDouble(Position::x).min().orElseThrow();
        double y=poses.values().stream().mapToDouble(Position::y).min().orElseThrow();
        List<Footprint> tiles=new ArrayList<>();
        Set<Long> used=new HashSet<>();
        int width=0, height=0;
        try (var log=output(dir,"layout.tsv","tile","x_um","y_um","x_px","y_px","width","height","shift_x_um","shift_y_um")) {
            for (var entry : poses.entrySet()) {
                Position p=entry.getValue();
                int dx=coordinate(p.x,x,s.x,snap), dy=coordinate(p.y,y,s.y,snap);
                if (!used.add(((long)dy<<32)|dx)) throw new IOException("Duplicate tile origin at "+dx+","+dy);
                tiles.add(new Footprint(entry.getKey(),dx,dy,p.width,p.height));
                width=Math.max(width,Math.addExact(dx,p.width));
                height=Math.max(height,Math.addExact(dy,p.height));
                log.printRecord(entry.getKey(),p.x,p.y,dx,dy,p.width,p.height,x+dx*s.x-p.x,y+dy*s.y-p.y);
            }
        }
        if (width>bandLimit()) throw new IOException("Mosaic too wide for a processing band. Check units and tile coordinates");
        return new Grid(tiles,x,y,width,height,s);
    }

    private static int bandLimit() {
        return (int)Math.min(4_194_304L,Math.max(1,Runtime.getRuntime().maxMemory()/128));
    }

    private static int[] coverageBand(Grid grid,int top,int rows) throws IOException {
        int[] counts=new int[grid.width*rows];
        for (Footprint tile : grid.tiles) {
            int end=Math.min(top+rows,tile.y+tile.height);
            for (int y=Math.max(top,tile.y);y<end;y++) {
                int start=(y-top)*grid.width+tile.x;
                for (int k=start;k<start+tile.width;k++) {
                    if (++counts[k]>65535) throw new IOException("Tile overlap exceeds uint16 coverage capacity");
                }
            }
        }
        return counts;
    }

    private static void checkExtent(Grid grid,Collection<Acquisition> groups,Path dir,boolean gaps) throws IOException {
        long pixels=(long)grid.width*grid.height, area=0, bytesPerPixel=2;
        for (Footprint tile : grid.tiles) area=Math.addExact(area,(long)tile.width*tile.height);
        if (!gaps && pixels>area) throw new IOException("Tile coverage cannot span the mosaic. Check units, missing tiles or --allow-gaps true");
        for (Acquisition a : groups) bytesPerPixel+=a.bits/8;
        long bytes=Math.multiplyExact(pixels,bytesPerPixel);
        long free=Files.getFileStore(dir).getUsableSpace();
        if (free>0 && bytes>free)
            throw new IOException("Projected pixels require at least "+bytes+" bytes. Check units or use a larger output volume");
    }

    private static Coverage coverage(Grid grid,Path dir,boolean gaps) throws IOException {
        long empty=0, overlap=0;
        int maximum=0;
        try (var writer=new Mosaic(dir.resolve("coverage.ome.tif"),grid,"Tile coverage","count",16)) {
            for (int y=0;y<grid.height;) {
                int rows=Math.min(grid.height-y,bandLimit()/grid.width);
                int[] band=coverageBand(grid,y,rows);
                for (int c : band) {
                    if (c==0) empty++;
                    if (c>1) overlap++;
                    maximum=Math.max(maximum,c);
                }
                if (empty>0 && !gaps) throw new IOException("Uncovered pixels. Check tile placement or use --allow-gaps true");
                writer.write(band);
                y+=rows;
            }
        }
        return new Coverage(empty,overlap,maximum);
    }

    // Work in horizontal bands. Neither the full Z volume nor the whole mosaic must fit into RAM.
    private static void project(Path file,Grid grid,Key key,Acquisition group,int depth,boolean mean,
                                boolean projectFirst) throws IOException {
        try (var writer=new Mosaic(file,grid,key.cycle,key.channel,group.bits)) {
            for (int top=0; top<grid.height;) {
                int rows=Math.min(grid.height-top,bandLimit()/grid.width);
                int[] output=new int[grid.width*rows];
                int[] counts=mean ? coverageBand(grid,top,rows) : null;
                long[] sums=mean ? new long[output.length] : null;
                // Maximum commutes with projection. The mean does not.
                boolean projectTiles=mean && projectFirst;
                int passes=projectTiles ? 1 : depth;
                for (int pass=0;pass<passes;pass++) {
                    if (mean) Arrays.fill(sums,0);
                    for (Footprint tile : grid.tiles) {
                        int y=Math.max(top,tile.y);
                        int height=Math.min(top+rows,tile.y+tile.height)-y;
                        if (height<=0) continue;
                        var stack=group.tiles.get(tile.tile);
                        var region=new Rectangle(0,y-tile.y,tile.width,height);
                        int[] values=read(stack.get(pass+1),region);
                        if (projectTiles) {
                            for (int z=2;z<=depth;z++) {
                                int[] other=read(stack.get(z),region);
                                for (int k=0;k<values.length;k++) values[k]=Math.max(values[k],other[k]);
                            }
                        }
                        int p=0;
                        for (int j=0;j<height;j++) {
                            int start=(y-top+j)*grid.width+tile.x;
                            for (int k=start;k<start+tile.width;k++) {
                                if (mean) sums[k]+=values[p++];
                                else output[k]=Math.max(output[k],values[p++]);
                            }
                        }
                    }
                    if (mean) for (int i=0;i<output.length;i++) {
                        if (counts[i]>0) output[i]=Math.max(output[i],(int)((sums[i]+counts[i]/2)/counts[i]));
                    }
                }
                writer.write(output);
                top+=rows;
            }
        }
    }

    private static int[] read(Plane plane,Rectangle region) throws IOException {
        Path path=plane.source.file.path();
        try (var stream=ImageIO.createImageInputStream(path.toFile())) {
            var r=reader(stream,path);
            try {
                var param=r.getDefaultReadParam();
                param.setSourceRegion(region);
                var raster=r.read(plane.page,param).getRaster();
                if (raster.getWidth()!=region.width || raster.getHeight()!=region.height || raster.getNumBands()!=1)
                    throw new IOException("Unexpected decoded plane in "+path);
                return raster.getSamples(0,0,region.width,region.height,0,(int[])null);
            } finally { r.dispose(); }
        }
    }

    /** A single projected plane. The source Z step is recorded in projections.tsv. */
    private static final class Mosaic implements AutoCloseable {
        private final OutputStream stream;
        private final int bits;
        private final ImarisImageTiff.Layout layout;
        private long bytes;

        Mosaic(Path file,Grid g,String cycle,String channel,int bits) throws IOException {
            this.bits=bits;
            byte[] xml=(String.format(Locale.ROOT,"""
                    <?xml version="1.0" encoding="UTF-8"?>
                    <OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06">
                    <Image ID="Image:0" Name="%s">
                    <Pixels ID="Pixels:0" DimensionOrder="XYZCT" Type="uint%d" SizeX="%d" SizeY="%d" SizeZ="1" SizeC="1" SizeT="1"
                     PhysicalSizeX="%s" PhysicalSizeY="%s" PhysicalSizeXUnit="&#181;m" PhysicalSizeYUnit="&#181;m">
                    <Channel ID="Channel:0:0" Name="%s" SamplesPerPixel="1"/>
                    <TiffData IFD="0" PlaneCount="1"/>
                    <Plane TheC="0" TheZ="0" TheT="0" PositionX="%s" PositionY="%s" PositionXUnit="&#181;m" PositionYUnit="&#181;m"/>
                    </Pixels></Image></OME>""",cycle,bits,g.width,g.height,g.spacing.x,g.spacing.y,channel,g.x,g.y)
                    +"\0").getBytes(StandardCharsets.US_ASCII);
            layout=ImarisImageTiff.Layout.forImage(g.width,g.height,1,bits/8,xml.length);
            stream=new BufferedOutputStream(Files.newOutputStream(file));
            try {
                ImarisImageTiff.directories(stream,layout,g.width,g.height,1,bits,false,xml);
            } catch (IOException | RuntimeException e) {
                stream.close();
                throw e;
            }
        }
        void write(int[] data) throws IOException {
            byte[] raw=new byte[data.length*(bits/8)];
            int n=0;
            for (int value : data) {
                raw[n++]=(byte)value;
                if (bits==16) raw[n++]=(byte)(value>>>8);
            }
            stream.write(raw);
            bytes+=raw.length;
        }
        @Override public void close() throws IOException {
            try (stream) {
                if (bytes!=layout.planeBytes()) throw new IOException("Incomplete projected image");
                for (long i=bytes;i<layout.planeStride();i++) stream.write(0);
            }
        }
    }
}
