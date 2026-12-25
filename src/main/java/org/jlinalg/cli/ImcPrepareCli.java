/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.stats.NumpyRandomState;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P040. Offline conversion of one rectangular IMC acquisition and preparation of a training crop. */
final class ImcPrepareCli {
    private ImcPrepareCli() {}
    private static final String HELP="""
            imc-prepare snr --input planes.tsv --out NEW
              Supply image_id, marker, image and page (one-based TIFF), optionally mask and mask_page.
              Apply one EBImage-style Otsu threshold per plane. See docs/literature/imc-snr.md.
            imc-prepare list --input RUN.mcd --out NEW
            imc-prepare export --input RUN.mcd --acquisition ID [--pixel-um N] --out NEW
              List MCD v2 metadata or export one acquisition as raw float32 OME-TIFF and channel CSV.
              Choose the acquisition_id from list. See docs/literature/mcd.md.
            imc-prepare convert --input ROI.txt --panel panel.csv --out NEW
              [--hpf 50|off] [--pixel-um N] [--crop-size 500 | --crop-um N]
              [--crop-at X,Y | --seed-name FILENAME]
              For an MCD file replace --input ROI.txt with --input RUN.mcd --acquisition ID.
              Supply panel CSV columns Metal Tag,full,ilastik for convert.
              Writes float32 raw OME-TIFF, two filtered uint16 stacks and a 2x training stack and crop.
              Crop sizes and X,Y use the upscaled grid. --crop-um requires --pixel-um.
              No classifier or mask generation. See docs/literature/imc-prepare.md.
              SKIP3 missing files. FAIL2 invalid inputs or settings.
            """;
    private static final List<String> HEADER=List.of("Start_push","End_push","Pushes_duration","X","Y","Z");
    private static final Pattern CHANNEL=Pattern.compile("^(.*)\\(([a-zA-Z]+)([0-9]+)[^0-9]*\\)$");
    private static final String ILASTIK="acquisition_ilastik";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var allowed=switch (mode) {
                case "snr", "list" -> Set.of("input","out");
                case "export" -> Set.of("input","out","acquisition","pixel-um");
                case "convert" -> Set.of("input","panel","out","hpf","pixel-um","crop-size","crop-um",
                        "crop-at","seed-name","acquisition");
                default -> throw new IllegalArgumentException("Choose snr, list, export or convert");
            };
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("imc-prepare",mode,opt,out,err,(dir,m,w)->prepare(mode,opt,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See imc-prepare --help.");
            return 2;
        }
    }

    record Channel(String label,String tag,int mass) {}
    record Image(int width,int height,List<Channel> channels,float[][] pixels) {}
    record Panel(List<Integer> full,List<Integer> ilastik) {}
    record Crop(int x,int y,int width,int height,long seed) {}

    private static void prepare(String mode,Map<String,String> opt,Path dir,Map<String,Object> m,List<String> warnings)
            throws Exception {
        if (mode.equals("snr")) {
            ImcSnr.run(opt,dir,m,warnings);
            return;
        }
        Pin source=input(opt,"input");
        if (mode.equals("list")) {
            McdPixels.inventory(source.path(),dir,m,warnings);
            source.check();
            return;
        }
        boolean mcd=mode.equals("export") || opt.containsKey("acquisition")
                || source.path().getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".mcd");
        double pixel=FollowupSupport.number(opt,"pixel-um",1);
        if (pixel<=0 || pixel/2==0) throw new IOException("Supply a positive --pixel-um");
        boolean calibrated=opt.containsKey("pixel-um");
        Image image=mcd ? McdPixels.select(source.path(),opt,m,warnings) : read(source.path());
        if (mode.equals("export")) {
            raw(dir,image,calibrated?pixel:0);
            source.check();
            return;
        }
        Pin panelFile=input(opt,"panel");
        Panel selection=panel(panelFile.path(),image.channels);
        String value=opt.getOrDefault("hpf","50");
        double threshold=value.equals("off") ? Double.POSITIVE_INFINITY : number(value,"hpf");
        if (threshold<0 || (!value.equals("off") && !Float.isFinite((float)threshold)))
            throw new IOException("Use a nonnegative float32 hot-pixel threshold or off");
        int size=FollowupSupport.integer(opt,"crop-size",500,1,Integer.MAX_VALUE);
        if (opt.containsKey("crop-um")) {
            if (!calibrated || opt.containsKey("crop-size")) throw new IOException("Use --crop-um with --pixel-um and omit --crop-size");
            double px=number(opt.get("crop-um"),"crop-um")*2/pixel;
            if (!(px>=1 && px<=Integer.MAX_VALUE && Math.abs(px-Math.rint(px))<1e-7))
                throw new IOException("Physical crop must span a positive integer number of upscaled pixels");
            size=(int)Math.rint(px);
        }
        int width=Math.multiplyExact(image.width,2),height=Math.multiplyExact(image.height,2);
        if ((long)width*height>Integer.MAX_VALUE-8) throw new IOException("Upscaled image is too large");
        if (opt.containsKey("crop-at") && opt.containsKey("seed-name")) throw new IOException("Choose explicit crop coordinates or a seed name");
        String stem=source.path().getFileName().toString().replaceFirst("(?i)\\.txt(?:\\.gz)?$","");
        if (mcd) stem=stem.replaceFirst("(?i)[.]mcd$","")+"_s"+m.get("slide_id")+"_a"+m.get("acquisition_id");
        String seed=opt.getOrDefault("seed-name",stem+"_ilastik.tiff");
        Crop crop=crop(width,height,size,opt.get("crop-at"),seed);
        if (opt.containsKey("crop-at")) {
            String[] xy=opt.get("crop-at").split(",",-1);
            if (coordinate(xy[0])!=crop.x || coordinate(xy[1])!=crop.y)
                warnings.add("Crop origin was shifted to fit the upscaled field. Check crop.tsv.");
        }
        if (crop.width<size || crop.height<size)
            warnings.add("Crop limited to the available upscaled image. Check crop.tsv for actual dimensions.");
        if (!opt.containsKey("crop-um") && !opt.containsKey("crop-size"))
            warnings.add("Using the archived project's 500-pixel crop on the 2x grid. The article reports 50 um. "
                    +"Supply --crop-um 50 and the measured --pixel-um for the physical-size interpretation.");
        m.put("reference","ImcSegmentationPipeline v3.6, readimc 0.9.2, P040 project 1");
        m.put("panel_sha256",panelFile.sha256());
        m.put("size_xy",List.of(image.width,image.height));
        m.put("hpf",value);
        if (calibrated) m.put("source_pixel_um",pixel);
        m.put("full_channels",selection.full.size());
        m.put("ilastik_channels",selection.ilastik.size());
        if (crop.seed>=0) m.put("crop_seed_name",seed);

        raw(dir,image,calibrated?pixel:0);
        filter(dir,image,selection,threshold,m);
        stack(dir,image,selection.full,"acquisition_full",calibrated?pixel:0);
        stack(dir,image,selection.ilastik,ILASTIK,calibrated?pixel:0);
        training(dir,image,selection.ilastik,width,height,crop,calibrated?pixel/2:0);
        source.check();
        panelFile.check();
    }

    static Channel channel(String header) throws IOException {
        var match=CHANNEL.matcher(header);
        if (!match.matches()) throw new IOException("Expected an isotope in parentheses in "+header);
        int mass=positive(match.group(3),"isotope mass");
        return new Channel(match.group(1),match.group(2)+mass,mass);
    }

    private static int coordinate(String token) throws IOException {
        double v=number(token,"coordinate");
        if (v<0 || v>=Integer.MAX_VALUE || Math.rint(v)!=v) throw new IOException("Expected nonnegative integer coordinate, found "+token);
        return (int)v;
    }

    // Validate the dense coordinate grid before allocating channel planes. Input order is arbitrary.
    static Image read(Path path) throws IOException {
        List<Channel> channels=new ArrayList<>();
        Set<String> seen=new HashSet<>();
        int w=0,h=0;
        long rows=0;
        String first;
        try (var r=FollowupSupport.textReader(path)) {
            first=r.readLine();
            if (first==null) throw new IOException("Empty acquisition");
            String[] header=first.split("\t",-1);
            if (header.length<7 || !Arrays.asList(header).subList(0,6).equals(HEADER))
                throw new IOException("Use one tab-delimited IMC text export with columns "+HEADER+" then measurement channels");
            for (int i=6;i<header.length;i++) {
                Channel c=channel(header[i]);
                if (!seen.add(c.tag)) throw new IOException("Duplicate channel "+c.tag);
                channels.add(c);
            }
            for (String s;(s=r.readLine())!=null;) {
                String[] v=s.split("\t",7);
                if (v.length!=7) throw new IOException("Incomplete coordinate row "+(rows+2));
                w=Math.max(w,1+coordinate(v[3]));
                h=Math.max(h,1+coordinate(v[4]));
                rows++;
            }
        }
        if (rows==0 || (long)w*h!=rows) throw new IOException("The ROI must cover a complete 2D rectangle starting at X=0, Y=0");
        if (rows>Integer.MAX_VALUE/4 || rows*(4L*channels.size()+40)>Runtime.getRuntime().maxMemory()/2)
            throw new IOException("Image exceeds the memory estimate. Select a smaller ROI or increase the Java heap");
        int n=(int)rows;
        float[][] data=new float[channels.size()][n];
        var filled=new BitSet(n);
        try (var r=FollowupSupport.textReader(path)) {
            if (!first.equals(r.readLine())) throw new IOException("Input header changed during conversion");
            for (String s;(s=r.readLine())!=null;) {
                String[] v=s.split("\t",-1);
                if (v.length!=channels.size()+6) throw new IOException("Inconsistent number of IMC columns");
                int x=coordinate(v[3]),y=coordinate(v[4]);
                if (x>=w || y>=h || filled.get(y*w+x)) throw new IOException("Unexpected or duplicate coordinate "+x+","+y);
                filled.set(y*w+x);
                for (int i=0;i<v.length;i++) {
                    float f=Float.parseFloat(v[i]);
                    if (!Float.isFinite(f)) throw new IOException("Nonfinite data at "+x+","+y);
                    if (i>=6) data[i-6][y*w+x]=f;
                }
            }
        }
        if (filled.cardinality()!=n) throw new IOException("Missing image coordinates");
        return new Image(w,h,channels,data);
    }

    static Panel panel(Path path,List<Channel> channels) throws IOException {
        Map<String,Integer> index=new HashMap<>();
        for (int i=0;i<channels.size();i++) index.put(channels.get(i).tag,i);
        Set<String> seen=new HashSet<>();
        List<Integer> full=new ArrayList<>(),ilastik=new ArrayList<>();
        try (var csv=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get()
                .parse(FollowupSupport.textReader(path))) {
            var header=csv.getHeaderNames();
            if (new HashSet<>(header).size()!=header.size() || !header.containsAll(List.of("Metal Tag","full","ilastik")))
                throw new IOException("Supply CSV panel columns Metal Tag,full,ilastik with unique headers");
            for (var row : csv) {
                String tag=field(row,"Metal Tag"),a=field(row,"full"),b=field(row,"ilastik");
                if (!seen.add(tag) || !Set.of("0","1").contains(a) || !Set.of("0","1").contains(b))
                    throw new IOException("Use unique panel tags and binary full and ilastik flags for "+tag);
                if (a.equals("0") && b.equals("0")) continue;
                Integer id=index.get(tag);
                if (id==null) throw new IOException("Missing selected metal tag "+tag);
                if (a.equals("1")) full.add(id);
                if (b.equals("1")) ilastik.add(id);
            }
        }
        if (full.isEmpty() || ilastik.isEmpty()) throw new IOException("Select at least one channel in each panel column");
        Comparator<Integer> byMass=Comparator.comparingInt(i->channels.get(i).mass);
        full.sort(byMass);
        ilastik.sort(byMass);
        return new Panel(full,ilastik);
    }

    // Legacy RandomState.randint uses bitmask rejection with an exclusive upper limit.
    private static int start(NumpyRandomState rng,int difference) {
        if (difference<=1) return 0;
        int mask=-1>>>Integer.numberOfLeadingZeros(difference-1),v;
        do { v=rng.nextInt()&mask; } while (v>=difference);
        return v;
    }

    static Crop crop(int width,int height,int size,String location,String name) throws Exception {
        int x,y;
        long seed=-1;
        if (location!=null) {
            String[] pair=location.split(",",-1);
            if (pair.length!=2) throw new IOException("Specify --crop-at X,Y on the upscaled grid");
            x=Math.min(coordinate(pair[0]),Math.max(0,width-size));
            y=Math.min(coordinate(pair[1]),Math.max(0,height-size));
        } else {
            if (name.isBlank()) throw new IOException("Supply a nonblank --seed-name");
            // Match CropImage's deterministic filename-to-seed transformation.
            byte[] digest=MessageDigest.getInstance("MD5").digest(name.getBytes(StandardCharsets.UTF_8));
            seed=Integer.toUnsignedLong(ByteBuffer.wrap(digest).getInt(12));
            var rng=new NumpyRandomState(seed);
            y=start(rng,height-size);
            x=start(rng,width-size);
        }
        return new Crop(x,y,Math.min(size,width),Math.min(size,height),seed);
    }

    private static String escape(String text) {
        return text.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;").replace("\"","&quot;");
    }

    private static void raw(Path dir,Image image,double pixel) throws IOException {
        StringBuilder xml=new StringBuilder("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
                .append("<OME xmlns=\"http://www.openmicroscopy.org/Schemas/OME/2016-06\">")
                .append("<Image ID=\"Image:0\"><Pixels ID=\"Pixels:0\" Type=\"float\" DimensionOrder=\"XYCZT\"")
                .append(" SizeX=\"").append(image.width).append("\" SizeY=\"").append(image.height)
                .append("\" SizeC=\"").append(image.channels.size()).append("\" SizeZ=\"1\" SizeT=\"1\"");
        if (pixel>0) xml.append(" PhysicalSizeX=\"").append(pixel).append("\" PhysicalSizeY=\"").append(pixel).append("\"");
        xml.append(">");
        try (var csv=CSVFormat.DEFAULT.print(Files.newBufferedWriter(dir.resolve("acquisition.csv")))) {
            csv.printRecord("channel_name","channel_label");
            int index=0;
            for (Channel c : image.channels) {
                csv.printRecord(c.tag,c.label);
                xml.append("<Channel ID=\"Channel:0:").append(index++).append("\" SamplesPerPixel=\"1\" Name=\"")
                        .append(escape(c.label.isEmpty()?c.tag:c.label)).append("\" Fluor=\"").append(c.tag).append("\"/>");
            }
        }
        xml.append("<TiffData IFD=\"0\" PlaneCount=\"").append(image.channels.size()).append("\"/></Pixels></Image></OME>");
        write(dir.resolve("acquisition.ome.tiff"),image.width,image.height,image.channels.size(),xml.toString(),
                true,(page,x,y)->image.pixels[page][y*image.width+x]);
    }

    private static void filter(Path dir,Image image,Panel panel,double threshold,Map<String,Object> manifest) throws IOException {
        int n=image.width*image.height;
        double[] scratch=new double[n];
        long total=0;
        try (var audit=output(dir,"channel-audit.tsv","acquisition_page","metal_tag","label","full_page",
                "ilastik_page","hot_pixels","fractional_pixels")) {
            for (int i=0;i<image.channels.size();i++) {
                int full=panel.full.indexOf(i)+1,ila=panel.ilastik.indexOf(i)+1;
                Channel channel=image.channels.get(i);
                if (full==0 && ila==0) {
                    audit.printRecord(i+1,channel.tag,channel.label,0,0,"NA","NA");
                    continue;
                }
                float[] values=image.pixels[i];
                long changed=0;
                if (Double.isFinite(threshold)) {
                    for (int j=0;j<n;j++) scratch[j]=values[j];
                    changed=SteinbockHotPixels.filter(scratch,values,image.width,image.height,threshold);
                }
                total+=changed;
                int fractional=0;
                for (int j=0;j<n;j++) {
                    if (values[j]<0 || values[j]>=65536)
                        throw new IOException("Filtered "+channel.tag+" intensity outside uint16 range at "+j%image.width+","+j/image.width);
                    int integer=(int)values[j];
                    if (integer!=values[j]) fractional++;
                    values[j]=integer;
                }
                audit.printRecord(i+1,channel.tag,channel.label,full,ila,changed,fractional);
            }
        }
        manifest.put("hot_pixels_unique_channels",total);
    }

    private static String description(int pages,double pixel) {
        return "ImageJ=1.54\nimages="+pages+"\nchannels="+pages+"\nhyperstack=true\nmode=grayscale\n"
                +(pixel>0?"unit=um\npixel_width="+pixel+"\npixel_height="+pixel+"\n":"");
    }

    private static void stack(Path dir,Image image,List<Integer> order,String name,double pixel) throws IOException {
        write(dir.resolve(name+".tiff"),image.width,image.height,order.size(),description(order.size(),pixel),
                false,(page,x,y)->image.pixels[order.get(page)][y*image.width+x]);
        Files.writeString(dir.resolve(name+".csv"),String.join("\n",order.stream().map(i->image.channels.get(i).tag).toList()));
    }

    // The upscaled output uses pixel centers. Symmetric edges replicate the extreme sample for a 2x resize.
    static double interpolate(float[] p,int w,int h,int x,int y) {
        int u=x/2,v=y/2;
        int a=(x&1)==0 ? Math.max(0,u-1) : Math.min(w-1,u+1);
        int b=(y&1)==0 ? Math.max(0,v-1) : Math.min(h-1,v+1);
        return (float)((9.0*p[v*w+u]+3.0*p[v*w+a]+3.0*p[b*w+u]+p[b*w+a])/16);
    }

    private static void training(Path dir,Image image,List<Integer> order,int width,int height,Crop crop,double pixel)
            throws IOException {
        float[] mean=new float[image.width*image.height];
        for (int j=0;j<mean.length;j++) {
            double sum=0;
            for (int id : order) sum+=image.pixels[id][j];
            mean[j]=(float)Math.min(65535,100*sum/order.size());
        }
        int pages=order.size()+1;
        String desc=description(pages,pixel);
        Samples resized=(page,x,y)->interpolate(page==0?mean:image.pixels[order.get(page-1)],image.width,image.height,x,y);
        write(dir.resolve(ILASTIK+"_s2.tiff"),width,height,pages,desc,false,resized);
        write(dir.resolve("crop.tiff"),crop.width,crop.height,pages,desc,false,
                (page,x,y)->resized.value(page,x+crop.x,y+crop.y));
        try (var table=output(dir,"crop.tsv","x","y","width","height","pixel_um","width_um","height_um","seed")) {
            table.printRecord(crop.x,crop.y,crop.width,crop.height,pixel>0?pixel:"NA",pixel>0?crop.width*pixel:"NA",
                    pixel>0?crop.height*pixel:"NA",crop.seed<0?"NA":crop.seed);
        }
    }

    @FunctionalInterface private interface Samples { double value(int page,int x,int y); }

    private static void write(Path path,int width,int height,int pages,String desc,boolean raw,Samples values)
            throws IOException {
        byte[] metadata=(desc+"\0").getBytes(StandardCharsets.UTF_8);
        var layout=ImarisImageTiff.Layout.forImage(width,height,pages,raw?4:2,metadata.length);
        var buffer=ByteBuffer.allocate(65536).order(ByteOrder.LITTLE_ENDIAN);
        try (var out=new BufferedOutputStream(Files.newOutputStream(path))) {
            ImarisImageTiff.directories(out,layout,width,height,pages,raw?32:16,raw,metadata);
            for (int page=0;page<pages;page++) {
                for (int y=0;y<height;y++) for (int x=0;x<width;x++) {
                    if (!buffer.hasRemaining()) {
                        out.write(buffer.array());
                        buffer.clear();
                    }
                    double sample=values.value(page,x,y);
                    if (raw) buffer.putFloat((float)sample);
                    else buffer.putShort((short)Math.rint(sample));
                }
                out.write(buffer.array(),0,buffer.position());
                buffer.clear();
                for (long i=layout.planeBytes();i<layout.planeStride();i++) out.write(0);
            }
        }
        if (Files.size(path)!=layout.fileBytes()) throw new IOException("Incomplete output "+path.getFileName());
    }
}
