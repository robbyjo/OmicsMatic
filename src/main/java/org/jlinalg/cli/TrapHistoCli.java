/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import javax.imageio.stream.FileImageInputStream;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R016. Supervised, calibrated 2-D morphometry of TRAP-stained bone sections. */
final class TrapHistoCli {
    private TrapHistoCli() {}
    private static final String HELP = """
            trap-histo measure --image RGB.png --um-per-pixel U --out NEW
              (--r016 LEFT,PLATE_Y | --roi X,Y,WIDTH,HEIGHT | --roi-mask MASK.png)
              [--bone H1,H2,S1,S2,B1,B2] [--bone-seed S] [--trap H1,H2,S1,S2,B1,B2]
              [--bone-mask MASK.png --trap-mask MASK.png] instead of color thresholds
              [--close-bone N] [--fill-holes 0|1] [--erode-bone N] [--merge N]
              [--min-pixels 1] [--gap-px 0]
            Coordinates are zero-based. R016 uses the top of a 750 um square 250 um below
            the growth plate. Hue is degrees, saturation and brightness are percentages.
            Masks are black/white full-frame images. Review overlay.png and parameters before use.
            SKIP3 restore missing files. FAIL2 check inputs, ROI and visible bone surface.
            See docs/literature/trap-histo.md for the discrete surface and proximity definitions.""";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("measure")) throw new IOException("Choose measure");
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of(
                    "image","um-per-pixel","out","r016","roi","roi-mask","bone","trap","bone-seed",
                    "bone-mask","trap-mask","close-bone","erode-bone","fill-holes","merge","min-pixels","gap-px"));
            return VariantScoreAnalysis.execute("trap-histo","measure",o,out,err,(dir,m,w) ->
                    new Field(o,m).analyze(dir,w));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See trap-histo --help.");
            return 2;
        }
    }

    private static int[] tuple(String s, int n, String name) throws IOException {
        String[] parts = s.split(",",-1);
        if (parts.length != n) throw new IOException("Check the number of entries in --"+name);
        int[] values = new int[n];
        for (int i=0; i<n; i++) values[i] = parts[i].equals("0") ? 0 : positive(parts[i],name);
        return values;
    }

    private record Hsb(int h1, int h2, int s1, int s2, int b1, int b2) {
        static Hsb parse(String s,String name) throws IOException {
            int[] v = tuple(s,6,name);
            if (v[0]>360 || v[1]>360 || v[2]>v[3] || v[3]>100 || v[4]>v[5] || v[5]>100)
                throw new IOException("Use hues in 0..360 and ordered saturation and brightness ranges in 0..100");
            return new Hsb(v[0],v[1],v[2],v[3],v[4],v[5]);
        }
        boolean matches(float[] hsb) {
            double h=hsb[0]*360, s=hsb[1]*100, b=hsb[2]*100;
            return (h1<=h2 ? h>=h1 && h<=h2 : h>=h1 || h<=h2)
                    && s>=s1 && s<=s2 && b>=b1 && b<=b2;
        }
    }

    private static BufferedImage image(Pin pin) throws IOException {
        try (var stream = new FileImageInputStream(pin.path().toFile())) {
            var readers = ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Supply a single opaque 8-bit RGB section or binary mask");
            var reader = readers.next();
            try {
                reader.setInput(stream);
                long pixels = (long)reader.getWidth(0)*reader.getHeight(0);
                if (pixels>16_000_000 || reader.getNumImages(true)!=1)
                    throw new IOException("Export one section of at most 16 million pixels");
                BufferedImage b = reader.read(0);
                pin.check();
                for (int depth : b.getColorModel().getComponentSize())
                    if (depth>8) throw new IOException("Convert the image to 8-bit channels before measuring");
                return b;
            } finally {
                reader.dispose();
            }
        }
    }

    private static void save(BufferedImage img,Path dest) throws IOException {
        if (!ImageIO.write(img,"PNG",dest.toFile())) throw new IOException("PNG writer unavailable");
    }

    private static final class Field {
        final Map<String,String> o;
        final Map<String,Object> manifest;
        final int width,height,size;
        final double um;
        final BufferedImage rgb;
        final boolean[] roi,bone,oc;
        final int[] queue;
        final int[] neighbors;

        Field(Map<String,String> opts, Map<String,Object> m) throws IOException {
            o = opts;
            manifest = m;
            um = number(FollowupSupport.required(o,"um-per-pixel"),"um-per-pixel");
            if (um<1e-6 || um>1e6) throw new IOException("Supply a positive microscope calibration in um/pixel");
            rgb = load("image");
            if (rgb.getColorModel().getNumColorComponents()!=3) throw new IOException("Supply an RGB section");
            width=rgb.getWidth();
            height=rgb.getHeight();
            size=width*height;
            neighbors = new int[]{-1,1,-width,width};
            queue = new int[size];
            roi = new boolean[size];
            bone = new boolean[size];
            oc = new boolean[size];
            int choices = (o.containsKey("r016")?1:0)+(o.containsKey("roi")?1:0)+(o.containsKey("roi-mask")?1:0);
            if (choices!=1) throw new IOException("Choose exactly one of --r016, --roi, --roi-mask");
            if (o.containsKey("roi-mask")) mask("roi-mask",roi);
            else {
                int[] box;
                if (o.containsKey("r016")) {
                    int[] l = tuple(o.get("r016"),2,"r016");
                    int side = Math.toIntExact(Math.round(750/um));
                    int top = Math.addExact(l[1],Math.toIntExact(Math.round(250/um)));
                    box = new int[]{l[0],top,side,side};
                    if (top==l[1]) throw new IOException("Insufficient resolution for 250 um offset");
                } else box = tuple(o.get("roi"),4,"roi");
                if (box[2]<1 || box[3]<1 || box[0]>width-box[2] || box[1]>height-box[3])
                    throw new IOException("ROI must have positive dimensions and fit fully inside the image");
                for (int y=box[1]; y<box[1]+box[3]; y++)
                    Arrays.fill(roi,y*width+box[0],y*width+box[0]+box[2],true);
                m.put("roi_xywh",Arrays.toString(box));
            }
            m.put("um_per_pixel",um);
            m.put("image_width",width);
            m.put("image_height",height);
            for (int i=0;i<size;i++) if (rgb.getRGB(i%width,i/width)>>>24 != 255)
                throw new IOException("Flatten transparent pixels before measuring");
        }

        BufferedImage load(String key) throws IOException {
            Pin p = input(o,key);
            manifest.put(key+"_sha256",p.sha256());
            return image(p);
        }

        void mask(String key,boolean[] result) throws IOException {
            BufferedImage b = load(key);
            if (b.getWidth()!=width || b.getHeight()!=height) throw new IOException("Check dimensions of --"+key);
            for (int i=0;i<size;i++) {
                int c = b.getRGB(i%width,i/width);
                if (c!=0xff000000 && c!=0xffffffff) throw new IOException("Use only opaque black and white in --"+key);
                result[i] = c==0xffffffff && (result==roi || roi[i]);
            }
        }

        void segment() throws IOException {
            if (o.containsKey("bone-mask") || o.containsKey("trap-mask")) {
                if (!o.containsKey("bone-mask") || !o.containsKey("trap-mask")
                        || o.containsKey("bone") || o.containsKey("trap") || o.containsKey("bone-seed"))
                    throw new IOException("Supply both masks without HSB options");
                mask("bone-mask",bone);
                mask("trap-mask",oc);
                return;
            }
            String blue = o.getOrDefault("bone","180,260,20,100,10,100");
            String red = o.getOrDefault("trap","325,25,35,100,10,100");
            Hsb b = Hsb.parse(blue,"bone"), t = Hsb.parse(red,"trap");
            int seed = FollowupSupport.integer(o,"bone-seed",b.s1,b.s1,b.s2);
            manifest.put("bone_hsb",blue);
            manifest.put("trap_hsb",red);
            manifest.put("bone_seed_percent",seed);
            boolean[] seeds = new boolean[size];
            float[] hsb = new float[3];
            for (int i=0;i<size;i++) if (roi[i]) {
                int v = rgb.getRGB(i%width,i/width);
                Color.RGBtoHSB((v>>16)&255,(v>>8)&255,v&255,hsb);
                bone[i] = b.matches(hsb);
                seeds[i] = bone[i] && hsb[1]*100>=seed;
                oc[i] = t.matches(hsb);
            }
            if (seed>b.s1) retain(bone,seeds,1,null);
        }

        // Repeated 3x3 square morphology, with the exterior of the ROI treated as background.
        boolean[] morph(boolean[] src,int steps,boolean expand) {
            if (steps==0) return src;
            boolean[] a = src.clone(), b = new boolean[size];
            for (int step=0;step<steps;step++) {
                for (int i=0;i<size;i++) if (roi[i]) {
                    int x=i%width, y=i/width;
                    boolean result=!expand;
                    scan: for (int yy=y-1;yy<=y+1;yy++) for (int xx=x-1;xx<=x+1;xx++) {
                        boolean on = xx>=0 && xx<width && yy>=0 && yy<height && a[yy*width+xx];
                        if (on==expand) {
                            result=expand;
                            break scan;
                        }
                    }
                    b[i]=result;
                }
                boolean[] tmp=a;
                a=b;
                b=tmp;
            }
            return a;
        }

        void close(boolean[] field,int radius) {
            if (radius==0) return;
            boolean[] fixed=morph(morph(field,radius,true),radius,false);
            for (int i=0;i<size;i++) field[i] |= fixed[i];
        }

        int neighbor(int i,int d) {
            if ((d==0 && i%width==0) || (d==1 && i%width==width-1)) return -1;
            int p=i+neighbors[d];
            return p<0 || p>=size || !roi[p] ? -1 : p;
        }

        // Flood marrow from every ROI boundary using four-connected background.
        void fill() {
            boolean[] outside=new boolean[size];
            int n=0;
            for (int i=0;i<size;i++) if (roi[i] && !bone[i]) {
                for (int d=0;d<4;d++) if (neighbor(i,d)<0) {
                    outside[i]=true;
                    queue[n++]=i;
                    break;
                }
            }
            for (int j=0;j<n;j++) for (int d=0;d<4;d++) {
                int p=neighbor(queue[j],d);
                if (p>=0 && !bone[p] && !outside[p]) {
                    outside[p]=true;
                    queue[n++]=p;
                }
            }
            for (int i=0;i<size;i++) bone[i]=roi[i] && !outside[i];
        }

        // Retain whole 8-connected components with a seed and enough foreground pixels.
        int retain(boolean[] field,boolean[] seed,int min,Writer objects) throws IOException {
            int count=0;
            boolean[] seen=new boolean[size];
            for (int i=0;i<size;i++) if (field[i] && !seen[i]) {
                seen[i]=true;
                queue[0]=i;
                boolean hit=false;
                long sx=0,sy=0;
                int n=1;
                for (int j=0;j<n;j++) {
                    int p=queue[j], x=p%width, y=p/width;
                    hit |= seed[p];
                    sx+=x;
                    sy+=y;
                    for (int yy=Math.max(0,y-1);yy<=Math.min(height-1,y+1);yy++)
                        for (int xx=Math.max(0,x-1);xx<=Math.min(width-1,x+1);xx++) {
                            int q=yy*width+xx;
                            if (field[q] && !seen[q]) {
                                seen[q]=true;
                                queue[n++]=q;
                            }
                        }
                }
                if (hit && n>=min) {
                    count++;
                    if (objects!=null) objects.write(count+"\t"+n+"\t"+n*um*um+"\t"+(double)sx/n+"\t"+(double)sy/n+"\n");
                } else {
                    for (int j=0;j<n;j++) field[queue[j]]=false;
                }
            }
            return count;
        }

        int radius(String name) {
            return FollowupSupport.integer(o,name,0,0,64);
        }

        void saveMask(boolean[] field,Path dest) throws IOException {
            var b = new BufferedImage(width,height,BufferedImage.TYPE_BYTE_BINARY);
            for (int i=0;i<size;i++) if (field[i]) b.setRGB(i%width,i/width,0xffffffff);
            save(b,dest);
        }

        void analyze(Path dir,List<String> warnings) throws IOException {
            segment();
            int gap=radius("gap-px"), min=positive(o.getOrDefault("min-pixels","1"),"min-pixels");
            for (int i=0;i<size;i++) if (bone[i] && oc[i])
                throw new IOException("Bone and TRAP overlap. Adjust thresholds or supply disjoint masks");
            close(bone,radius("close-bone"));
            if (FollowupSupport.integer(o,"fill-holes",0,0,1)==1) fill();
            int erode=radius("erode-bone");
            if (erode>0) retain(bone,morph(bone,erode,false),1,null);

            int tissue=0, area=0, surface=0, removed=0;
            boolean[] marrowSurface=new boolean[size];
            for (int i=0;i<size;i++) if (roi[i]) {
                tissue++;
                if (!bone[i]) continue;
                area++;
                if (oc[i]) {
                    oc[i]=false;
                    removed++;
                }
                for (int d=0;d<4;d++) {
                    int p=neighbor(i,d);
                    if (p>=0 && !bone[p]) {
                        marrowSurface[p]=true;
                        surface++;
                    }
                }
            }
            if (surface==0) throw new IOException("No measurable bone/marrow interface. Check ROI and bone mask");
            if (removed>0) warnings.add("Bone cleanup removed "+removed+" TRAP pixels. Inspect the corrected masks.");
            boolean[] near=morph(marrowSurface,gap,true);
            int fragments=retain(oc,near,1,null);
            close(oc,radius("merge"));
            for (int i=0;i<size;i++) if (bone[i]) oc[i]=false;
            int count;
            try (var rows=Files.newBufferedWriter(dir.resolve("objects.tsv"))) {
                rows.write("object_id\tpixels\tarea_um2\tcentroid_x_px\tcentroid_y_px\n");
                count=retain(oc,near,min,rows);
            }
            // Count internal bone/marrow faces once, even if two osteoclasts cover the same face.
            boolean[] reach=morph(oc,gap,true);
            int covered=0, ocPixels=0;
            BufferedImage overlay=new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
            for (int i=0;i<size;i++) {
                int x=i%width, y=i/width;
                int color=rgb.getRGB(x,y);
                if (!roi[i]) color=(color&0xfcfcfc)>>2;
                if (oc[i]) {
                    color=0xff3018;
                    ocPixels++;
                }
                if (bone[i]) {
                    boolean boundary=false, active=false;
                    for (int d=0;d<4;d++) {
                        int p=neighbor(i,d);
                        if (p>=0 && !bone[p]) {
                            boundary=true;
                            if (reach[p]) {
                                active=true;
                                covered++;
                            }
                        }
                    }
                    if (boundary) color=active?0xff00ff:0x00dfff;
                }
                overlay.setRGB(x,y,color);
            }
            saveMask(roi,dir.resolve("roi.png"));
            saveMask(bone,dir.resolve("bone.png"));
            saveMask(oc,dir.resolve("osteoclasts.png"));
            save(overlay,dir.resolve("overlay.png"));
            double bs=surface*um/1000, os=covered*um/1000;
            double ta=tissue*um*um/1e6, ba=area*um*um/1e6;
            Files.writeString(dir.resolve("measurements.tsv"),
                    "roi_px\tbone_px\toc_px\tBS_faces\tOcS_faces\tOcN\ttissue_mm2\tbone_mm2\tbone_pct"
                    +"\tBS_mm\tOcS_mm\tOcN_per_BS_mm\tOcS_per_BS_pct\tOcN_per_bone_mm2\tOcN_per_tissue_mm2\n"
                    +tissue+"\t"+area+"\t"+ocPixels+"\t"+surface+"\t"+covered+"\t"+count+"\t"+ta+"\t"+ba
                    +"\t"+100.0*area/tissue+"\t"+bs+"\t"+os+"\t"+count/bs+"\t"+100.0*covered/surface
                    +"\t"+count/ba+"\t"+count/ta+"\n");
            manifest.put("profile",o.containsKey("r016")?"R016 proximal humerus":"custom region");
            manifest.put("surface_estimator","Internal 4-neighbor grid faces, square pixel gap");
            manifest.put("proximal_fragments_before_merge",fragments);
            manifest.put("gap_px",gap);
            manifest.put("min_pixels",min);
            manifest.put("count",count);
            if (count==0) warnings.add("No qualifying osteoclasts. Check the TRAP mask, contact distance and area cutoff.");
            warnings.add("Supervised 2-D estimate. Review overlay.png, calibration and segmentation before interpretation. "
                    +"Use corrected masks in a new directory if needed. Components are candidate osteoclasts.");
        }
    }
}
