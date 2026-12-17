/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Two-dimensional Mesmer postprocessing for already predicted, registered probability fields. */
final class MesmerMasksCli {
    private MesmerMasksCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                mesmer-masks segment --input predictions.tiff --out NEW [--image markers.tiff --panel panel.csv]
                  [--cell-height 0.075] [--nuclear-height 0.1] [--interior 0.2] [--sigma 2]
                  [--min-area 15] [--fill-below 15]
                Four float32 CYX TIFF pages in order: whole-cell maxima, whole-cell interior,
                nuclear maxima, nuclear interior. All values are finite probabilities, 0 to 1.
                Writes separate uint16 TIFF instance masks and optional native Steinbock measurements.
                No model inference. SKIP3 restore missing files. FAIL2 check layout, thresholds or image alignment.
                See docs/literature/mesmer-masks.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("segment")) throw new IOException("Choose segment");
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of(
                    "out","input","image","panel","cell-height","nuclear-height","interior","sigma","min-area","fill-below"));
            return VariantScoreAnalysis.execute("mesmer-masks","segment",o,out,err,(dir,m,w) -> {
                Pin source=input(o,"input");
                if (o.containsKey("image")!=o.containsKey("panel"))
                    throw new IOException("Supply both --image and --panel for measurements");
                Pin image=o.containsKey("image")?input(o,"image"):null;
                Pin panel=o.containsKey("panel")?input(o,"panel"):null;
                var stack=SteinbockImage.open(source.path());
                if (stack.channels()!=4 || stack.width()<2 || stack.height()<2 ||
                        (long)stack.width()*stack.height()>8_000_000)
                    throw new IOException("Use four aligned 2-D channels of 2x2 or larger, at most 8 million pixels per plane");
                var grid=new Grid(stack.width(),stack.height());
                double sigma=FollowupSupport.number(o,"sigma",2);
                double level=FollowupSupport.number(o,"interior",0.2);
                if (!(sigma>=0 && sigma<=10 && level>=0 && level<1))
                    throw new IOException("Require sigma in [0,10] and interior threshold in [0,1)");
                int small=FollowupSupport.integer(o,"min-area",15,0,8_000_000);
                int holes=FollowupSupport.integer(o,"fill-below",15,0,8_000_000);
                m.put("prediction_sha256",source.sha256());
                m.put("interior_threshold",level);
                m.put("sigma_pixels",sigma);
                m.put("min_area",small);
                m.put("fill_below",holes);
                for (int i=0;i<2;i++) {
                    String name=i==0?"whole-cell":"nuclear";
                    double height=FollowupSupport.number(o,i==0?"cell-height":"nuclear-height",i==0?.075:.1);
                    if (!(height>0 && height<=1)) throw new IOException("Require maxima heights in (0,1]");
                    int[] mask=grid.segment(plane(stack,2*i),plane(stack,2*i+1),height,level,sigma,small,holes);
                    int count=Arrays.stream(mask).max().orElse(0);
                    if (count>65535) throw new IOException("More than 65535 instances. Use a smaller field");
                    if (count==0) w.add("Empty "+name+" mask. Check the channel order, peaks and area threshold.");
                    Path file=dir.resolve(name+".tiff");
                    save(file,mask,grid.width,grid.height);
                    m.put(name+"_objects",count);
                    m.put(name+"_height",height);
                    if (image!=null) {
                        var details=new LinkedHashMap<String,Object>();
                        var opts=Map.of("image",image.path().toString(),"panel",panel.path().toString(),
                                "mask",file.toString(),"mask-dtype","uint16","image-dtype","float32");
                        SteinbockNative.run("measure",opts,Files.createDirectory(dir.resolve(name)),details,w);
                        m.put(name+"_measurements",details);
                    }
                }
                source.check();
                if (image!=null) {
                    image.check();
                    panel.check();
                    m.put("panel_sha256",panel.sha256());
                }
                w.add("Postprocessing only. Inspect both masks against the input image. Cell and nuclear IDs are independent.");
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See mesmer-masks --help.");
            return 2;
        }
    }

    private static float[] plane(SteinbockImage image,int index) throws Exception {
        var page=image.page(index);
        if (page.format()!=3 || page.bits()!=32) throw new IOException("Supply float32 TIFF scores");
        double[] values=page.samples();
        float[] a=new float[values.length];
        for (int i=0;i<a.length;i++) {
            if (!(values[i]>=0 && values[i]<=1)) throw new IOException("Check probabilities on page "+(index+1));
            a[i]=(float)values[i];
        }
        return a;
    }

    private static void save(Path path,int[] mask,int width,int height) throws IOException {
        BufferedImage b=new BufferedImage(width,height,BufferedImage.TYPE_USHORT_GRAY);
        b.getRaster().setSamples(0,0,width,height,0,mask);
        if (!ImageIO.write(b,"TIFF",path.toFile())) throw new IOException("TIFF writer unavailable");
    }

    static final class Grid {
        final int width,height,n;
        final int[] queue;
        Grid(int width,int height) {
            this.width=width;
            this.height=height;
            n=width*height;
            queue=new int[n];
        }

        private static int reflect(int p,int length) {
            int x=Math.floorMod(p,2*length);
            return x>=length ? 2*length-1-x : x;
        }

        float[] gaussian(float[] src,double sigma) {
            int radius=(int)(4*sigma+0.5);
            if (radius==0) return src;
            double[] kernel=new double[2*radius+1];
            double sum=0;
            for (int k=-radius;k<=radius;k++) sum+=kernel[k+radius]=Math.exp(-0.5*k*k/(sigma*sigma));
            for (int k=0;k<kernel.length;k++) kernel[k]/=sum;
            // Vertical and horizontal passes round at the same float32 boundaries as ndimage.
            for (int pass=0;pass<2;pass++) {
                float[] result=new float[n];
                for (int i=0;i<n;i++) {
                    int x=i%width,y=i/width;
                    double value=0;
                    for (int k=-radius;k<=radius;k++) {
                        int p=pass==0?reflect(y+k,height)*width+x:y*width+reflect(x+k,width);
                        value+=src[p]*kernel[k+radius];
                    }
                    result[i]=(float)value;
                }
                src=result;
            }
            return src;
        }

        // Grayscale reconstruction by constrained dilation with a Euclidean radius-two disk.
        boolean[] peaks(float[] a,float h) {
            boolean[] pending=new boolean[n];
            float[] base=new float[n];
            float low=1,high=0;
            for (int i=0;i<n;i++) {
                low=Math.min(low,a[i]);
                high=Math.max(high,a[i]);
                base[i]=a[i]-h-2e-6f*a[i];
            }
            if (high-low<h) return pending;
            for (int i=0;i<n;i++) {
                pending[i]=true;
                queue[i]=i;
            }
            int head=0,tail=0,count=n;
            while (count>0) {
                int i=queue[head];
                head=(head+1)%n;
                pending[i]=false;
                count--;
                int y=i/width,x=i%width;
                for (int dy=-2;dy<=2;dy++) {
                    if (y+dy<0 || y+dy>=height) continue;
                    int r=2-Math.abs(dy);
                    for (int dx=-r;dx<=r;dx++) {
                        if (x+dx<0 || x+dx>=width) continue;
                        int p=i+dy*width+dx;
                        float raised=Math.min(base[i],a[p]);
                        if (raised<=base[p]) continue;
                        base[p]=raised;
                        if (!pending[p]) {
                            queue[tail]=p;
                            tail=(tail+1)%n;
                            pending[p]=true;
                            count++;
                        }
                    }
                }
            }
            for (int i=0;i<n;i++) pending[i]=a[i]-base[i]>=h;
            return pending;
        }

        private record Node(int pixel,float score,int age) implements Comparable<Node> {
            @Override public int compareTo(Node other) {
                int c=Float.compare(other.score,score);
                return c==0?Integer.compare(age,other.age):c;
            }
        }

        int[] segment(float[] a,float[] b,double h,double threshold,double sigma,int minArea,int holeLimit) {
            float[] interior=gaussian(b,sigma);
            boolean[] maxima=peaks(a,(float)h);
            int[] labels=new int[n];
            int last=0;
            for (int i=0;i<n;i++) if (maxima[i] && labels[i]==0) {
                labels[i]=++last;
                queue[0]=i;
                int end=1;
                for (int j=0;j<end;j++) {
                    int p=queue[j],x=p%width,y=p/width;
                    for (int yy=Math.max(0,y-1);yy<=Math.min(height-1,y+1);yy++)
                        for (int xx=Math.max(0,x-1);xx<=Math.min(width-1,x+1);xx++) {
                            int k=yy*width+xx;
                            if (maxima[k] && labels[k]==0) {
                                labels[k]=last;
                                queue[end++]=k;
                            }
                        }
                }
            }
            // Markers are 8-connected before masking. Flood only face neighbors above threshold.
            var front=new PriorityQueue<Node>();
            int age=0;
            for (int i=0;i<n;i++) {
                if (interior[i]<=(float)threshold) labels[i]=0;
                else if (labels[i]>0) front.add(new Node(i,interior[i],0));
            }
            int[] steps={-width,-1,1,width};
            while (!front.isEmpty()) {
                Node node=front.remove();
                int i=node.pixel;
                for (int step:steps) {
                    if ((step==-1 && i%width==0) || (step==1 && i%width==width-1)) continue;
                    int k=i+step;
                    if (k<0 || k>=n || labels[k]!=0 || interior[k]<=(float)threshold) continue;
                    labels[k]=labels[i];
                    front.add(new Node(k,Math.min(node.score,interior[k]),++age));
                }
            }
            int[] counts=new int[last+1];
            for (int v:labels) counts[v]++;
            for (int i=0;i<n;i++) if (counts[labels[i]]<minArea) labels[i]=0;
            if (holeLimit>1) fill(labels,last,holeLimit);
            Arrays.fill(counts,0);
            for (int v:labels) counts[v]++;
            int id=0;
            for (int i=1;i<=last;i++) if (counts[i]>0) counts[i]=++id;
            counts[0]=0;
            for (int i=0;i<n;i++) labels[i]=counts[labels[i]];
            return labels;
        }

        private void fill(int[] labels,int last,int limit) {
            int[] left=new int[last+1],top=new int[last+1],right=new int[last+1],bottom=new int[last+1];
            Arrays.fill(left,width);
            Arrays.fill(top,height);
            for (int i=0;i<n;i++) if (labels[i]>0) {
                int k=labels[i];
                left[k]=Math.min(left[k],i%width);
                top[k]=Math.min(top[k],i/width);
                right[k]=Math.max(right[k],i%width);
                bottom[k]=Math.max(bottom[k],i/width);
            }
            int[] seen=new int[n];
            for (int id=1;id<=last;id++) {
                int x0=left[id],x1=right[id],y0=top[id],y1=bottom[id];
                if (x0>x1 || y0>y1 || !hasHole(labels,id,x0,x1,y0,y1)) continue;
                // Match the label-patch operation, including small corner pockets touching the patch edge.
                for (int y=y0;y<=y1;y++) for (int x=x0;x<=x1;x++) {
                    int i=y*width+x;
                    if (labels[i]==id || seen[i]==id) continue;
                    seen[i]=id;
                    queue[0]=i;
                    int end=1;
                    for (int j=0;j<end;j++) {
                        int p=queue[j],xx=p%width,yy=p/width;
                        for (int d=0;d<4;d++) {
                            if (d==0 && xx==x0 || d==1 && xx==x1 || d==2 && yy==y0 || d==3 && yy==y1) continue;
                            int k=p+(d==0?-1:d==1?1:d==2?-width:width);
                            if (seen[k]!=id && labels[k]!=id) {
                                seen[k]=id;
                                queue[end++]=k;
                            }
                        }
                    }
                    if (end<limit) for (int j=0;j<end;j++) labels[queue[j]]=id;
                }
            }
        }

        // Four times the Euler number for eight-connected foreground, from padded 2x2 patterns.
        private boolean hasHole(int[] labels,int id,int x0,int x1,int y0,int y1) {
            int e=0;
            for (int y=y0-1;y<=y1;y++) for (int x=x0-1;x<=x1;x++) {
                int p=y*width+x;
                boolean a=x>=x0 && y>=y0 && labels[p]==id;
                boolean b=x<x1 && y>=y0 && labels[p+1]==id;
                boolean c=x>=x0 && y<y1 && labels[p+width]==id;
                boolean d=x<x1 && y<y1 && labels[p+width+1]==id;
                int inside=(a?1:0)+(b?1:0)+(c?1:0)+(d?1:0);
                if (inside==1) e++;
                if (inside==3) e--;
                if (inside==2 && a==d) e-=2;
            }
            return e<4;
        }
    }
}
