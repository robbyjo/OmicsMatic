/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** TissueTag label migration and OrganAxis from registered level maps (R021). */
final class TissueTagCli {
    private TissueTagCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    tissuetag transfer --level0 FILE.tif --level1 FILE.tif --labels FILE.tsv
                      --spots FILE.tsv --ppm N --spot-ppm N --median paper|package --out NEW
                      [--axis LEVEL,START,END or LEVEL,START,MIDDLE,END] [--max-distance-um N]
                      [--background VALUE] [--small error|zeros]
                    Supply registered unsigned 8-bit planes and level,value,label columns.
                    Spots need spot,x,y in pixels from the same origin. Scales are pixels per micrometre.
                    Transfer a 15 micrometre hexagonal grid and distances to 10 and 1 nearest points.
                    Paper uses a quarter of the spot radius. Package follows TissueTag 0.2.2.
                    SKIP3 missing input. FAIL2 invalid analysis. See docs/literature/tissuetag.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("transfer")) throw new IOException("Choose transfer");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("level0","level1","labels","spots","ppm","spot-ppm","median","out","axis",
                           "max-distance-um","background","small"));
            return VariantScoreAnalysis.execute("tissuetag","transfer",opts,out,err,(d,m,w)->transfer(opts,d,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See tissuetag --help.");
            return 2;
        }
    }

    private record Point(int id,double x,double y,int a,int b) {
        int value(int level) { return level==0?a:b; }
    }
    private record Label(int level,int value) implements Comparable<Label> {
        @Override public int compareTo(Label o) { return Integer.compare(256*level+value,256*o.level+o.value); }
        String column() { return "distance_"+level+"_"+value+"_um"; }
    }
    private static int code(String s,int max) throws IOException {
        try {
            int n=Integer.parseInt(s);
            if (n>=0 && n<=max) return n;
        } catch(NumberFormatException ignored) {}
        throw new IOException("Expected an integer from 0 through "+max+", found "+s);
    }
    private static double scale(Map<String,String> opts,String key) throws IOException {
        double n=number(FollowupSupport.required(opts,key),key);
        if (n<=0) throw new IOException("Use positive --"+key);
        return n;
    }

    // Median-split 2D tree. Keep every grid point, including self when computing group distances.
    private record Node(Point point,Node left,Node right) {
        static Node build(Point[] p,int lo,int hi,boolean horizontal) {
            if (lo==hi) return null;
            Arrays.sort(p,lo,hi,Comparator.comparingDouble(v->horizontal?v.x:v.y));
            int mid=(lo+hi)>>>1;
            return new Node(p[mid],build(p,lo,mid,!horizontal),build(p,mid+1,hi,!horizontal));
        }
        void visit(Query q,boolean horizontal) {
            double dx=q.x-point.x,dy=q.y-point.y;
            q.add(point,dx*dx+dy*dy);
            double d=horizontal?dx:dy;
            Node near=d<0?left:right,far=d<0?right:left;
            if (near!=null) near.visit(q,!horizontal);
            if (far!=null && d*d<=q.squared[q.squared.length-1]) far.visit(q,!horizontal);
        }
    }

    private static final class Query {
        final double[] squared;
        double x,y;
        Point nearest;
        boolean tied;
        Query(int k) { squared=new double[k]; }
        void search(Node tree,double x,double y) {
            this.x=x;
            this.y=y;
            nearest=null;
            tied=false;
            Arrays.fill(squared,Double.POSITIVE_INFINITY);
            tree.visit(this,true);
        }
        void add(Point p,double d) {
            if (d<squared[0]) {
                nearest=p;
                tied=false;
            } else if (d==squared[0]) {
                tied=true;
                if (p.id<nearest.id) nearest=p;
            }
            int i=squared.length-1;
            if (d>=squared[i]) return;
            while (i>0 && squared[i-1]>d) {
                squared[i]=squared[i-1];
                i--;
            }
            squared[i]=d;
        }
        double mean() {
            double sum=0;
            for (double d:squared) sum+=Math.sqrt(d);
            return sum/squared.length;
        }
    }

    private record Field(Label label,Node tree,Query query) {
        double mean(Point p) {
            if (tree==null) return 0;
            query.search(tree,p.x,p.y);
            return query.mean();
        }
    }

    static double radius(double spacing,String mode) throws IOException {
        double r=switch (mode) {
            case "paper" -> spacing/8;
            case "package" -> Math.rint(spacing/2)-1;
            default -> throw new IOException("Choose --median paper or package");
        };
        if (!(r>0)) throw new IOException("Empty median disk. Check --ppm");
        return r;
    }
    static int median(java.awt.image.Raster image,int x,int y,double radius,int[] hist) {
        Arrays.fill(hist,0);
        int n=0,bound=(int)Math.ceil(radius)-1;
        for (int dy=-bound;dy<=bound;dy++) {
            for (int dx=-bound;dx<=bound;dx++) {
                if ((double)dx*dx+(double)dy*dy<radius*radius) {
                    hist[image.getSample(x+dx,y+dy,0)]++;
                    n++;
                }
            }
        }
        int m=0;
        for (int v=0;v<256;v++) if ((m+=hist[v])>n/2) return v;
        throw new IllegalStateException("No pixels in sample");
    }
    private static List<Point> grid(CellProfilerTiff a,CellProfilerTiff b,double ppm,double radius) throws IOException {
        double step=15*ppm,dx=step*Math.sqrt(3)/2;
        // Match np.arange(start, stop, step) including the rounded increment.
        double nx=Math.ceil((a.width()-2*step-step)/dx),ny=Math.ceil((a.height()-step-step)/step);
        if (!(nx>0 && ny>0 && nx*ny<=Integer.MAX_VALUE) || step<1)
            throw new IOException("Check TIFF size and scale. Use at least one pixel per 15 micrometres and allow for grid margins");
        int[] hist=new int[256];
        List<Point> points=new ArrayList<>();
        for (int i=0;i<nx;i++) {
            double x=step+i*((step+dx)-step);
            for (int k=0;k<ny;k++) {
                double y=step+k*step+(i%2)*step/2;
                if (x>=a.width() || y>=a.height()) continue;
                int lx=(int)x,ly=(int)y;
                points.add(new Point(points.size(),x/ppm,y/ppm,
                        median(a.raster(),lx,ly,radius,hist),median(b.raster(),lx,ly,radius,hist)));
            }
        }
        return points;
    }
    private static Map<Label,String> labels(Path p) throws IOException {
        Map<Label,String> key=new TreeMap<>();
        Set<String> names=new HashSet<>();
        try (var table=open(p,"level","value","label")) {
            for (var row:table) {
                var l=new Label(code(field(row,"level"),1),code(field(row,"value"),255));
                String name=field(row,"label");
                if (key.put(l,name)!=null || !names.add(l.level+"/"+name))
                    throw new IOException("Use unique codes and unique label names within each level");
            }
        }
        return key;
    }
    private static List<Field> fields(List<Point> points,Map<Label,String> key,int bg,
                                     String small,List<String> warnings) throws IOException {
        Map<Label,List<Point>> groups=new TreeMap<>();
        for (var p:points) for (int i=0;i<2;i++) {
            var l=new Label(i,p.value(i));
            if (!key.containsKey(l)) throw new IOException("Supply a label for value "+l.value+" at level "+i);
            if (l.value!=bg) groups.computeIfAbsent(l,k->new ArrayList<>()).add(p);
        }
        if (!Set.of("error","zeros").contains(small)) throw new IOException("Choose --small error or zeros");
        var fields=new ArrayList<Field>();
        for (var entry:groups.entrySet()) {
            Label l=entry.getKey();
            Point[] members=entry.getValue().toArray(Point[]::new);
            int k=l.level==0?10:1;
            if (members.length<=k) {
                String problem="Level "+l.level+" value "+l.value+" has "+members.length+" points. TissueTag needs more than "+k;
                if (small.equals("error")) throw new IOException(problem+". Review the label map or choose --small zeros explicitly");
                warnings.add(problem+". Its zero-filled column is an upstream placeholder. Do not interpret it as a distance.");
                fields.add(new Field(l,null,null));
            } else fields.add(new Field(l,Node.build(members,0,members.length,true),new Query(k)));
        }
        for (int i:List.of(0,1)) if (fields.stream().noneMatch(f->f.label.level==i))
            throw new IOException("No sampled tissue at level "+i);
        for (Label l:key.keySet()) if (l.value!=bg && !groups.containsKey(l))
            warnings.add("Value "+l.value+" at level "+l.level+" has no grid points. Check that label and the sampling scale.");
        return fields;
    }
    private static int[] anchors(String spec,List<Field> fields) throws IOException {
        if (spec==null) return new int[0];
        String[] parts=spec.split(",",-1);
        if (parts.length<3 || parts.length>4) throw new IOException("Use --axis level,first,last or level,first,middle,last");
        int level=code(parts[0],1);
        int[] idx=new int[parts.length-1];
        Set<Integer> seen=new HashSet<>();
        for (int i=0;i<idx.length;i++) {
            int v=code(parts[i+1],255);
            if (!seen.add(v)) throw new IOException("Use different axis anchors");
            int j=0;
            while (j<fields.size() && !fields.get(j).label.equals(new Label(level,v))) j++;
            if (j==fields.size() || fields.get(j).tree==null)
                throw new IOException("Each axis anchor needs a populated structure with valid distances");
            idx[i]=j;
        }
        return idx;
    }
    static double axis(double[] d,int[] idx) {
        double score=0;
        for (int i=1;i<idx.length;i++) {
            double a=d[idx[i-1]],b=d[idx[i]];
            score+=(a-b)/(a+b);
        }
        return score/(idx.length-1);
    }
    private static String[] header(boolean spots,List<Field> fields,int[] idx) {
        List<String> names=new ArrayList<>();
        if (spots) names.addAll(List.of("spot","x","y","nearest_um","status"));
        names.addAll(List.of("grid","x_um","y_um","value_0","label_0","value_1","label_1"));
        for (var f:fields) names.add(f.label.column());
        if (idx.length>0) names.add("axis");
        return names.toArray(String[]::new);
    }
    private static void values(List<Object> row,Point p,Map<Label,String> key,List<Field> fields,int[] idx) {
        row.addAll(List.of(p.id,p.x,p.y,p.a,key.get(new Label(0,p.a)),p.b,key.get(new Label(1,p.b))));
        double[] d=new double[fields.size()];
        for (int i=0;i<fields.size();i++) {
            d[i]=fields.get(i).mean(p);
            row.add(d[i]);
        }
        if (idx.length>0) row.add(axis(d,idx));
    }

    private static CellProfilerTiff image(Path path) throws IOException {
        try (var in=javax.imageio.ImageIO.createImageInputStream(path.toFile())) {
            var readers=javax.imageio.ImageIO.getImageReaders(in);
            if (!readers.hasNext()) throw new IOException("Supply a TIFF plane");
            var reader=readers.next();
            try {
                reader.setInput(in);
                if (reader.getNumImages(true)!=1) throw new IOException("Export a single TIFF plane per level");
                var tags=javax.imageio.plugins.tiff.TIFFDirectory.createFromMetadata(reader.getImageMetadata(0));
                if (tags.containsTIFFField(274) && tags.getTIFFField(274).getAsInt(0)!=1)
                    throw new IOException("Use top-left TIFF orientation");
            } finally { reader.dispose(); }
        }
        var plane=CellProfilerTiff.read(path,1);
        if (plane.format()!=1 || plane.bits()!=8) throw new IOException("Export unsigned 8-bit grayscale TIFF labels");
        return plane;
    }

    private static void transfer(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        double ppm=scale(opts,"ppm"),spotPpm=scale(opts,"spot-ppm");
        double max=opts.containsKey("max-distance-um")?scale(opts,"max-distance-um"):1e11;
        String mode=FollowupSupport.required(opts,"median");
        String small=opts.getOrDefault("small","error");
        double r=radius(15*ppm,mode);
        int bg=opts.containsKey("background")?code(opts.get("background"),255):-1;
        var a=input(opts,"level0");
        var b=input(opts,"level1");
        var legend=input(opts,"labels");
        var spots=input(opts,"spots");
        var first=image(a.path());
        var second=image(b.path());
        if (first.width()!=second.width() || first.height()!=second.height())
            throw new IOException("Register the maps and supply matching dimensions");
        var key=labels(legend.path());
        var points=grid(first,second,ppm,r);
        var fields=fields(points,key,bg,small,warnings);
        int[] idx=anchors(opts.get("axis"),fields);
        Node all=Node.build(points.toArray(Point[]::new),0,points.size(),true);
        warnings.add("Check common origin, axis orientation and pixels per micrometre. Compare the grid with the source annotations.");
        warnings.add("Median disk radius "+r+" pixels ("+mode+"). The R021 text and TissueTag 0.2.2 use different radii.");
        if (idx.length>0) warnings.add("The selected OrganAxis anchors are user choices. R021 does not specify the final contrast.");
        try (var table=output(out,"grid.tsv",header(false,fields,idx))) {
            for (var p:points) {
                var row=new ArrayList<Object>();
                values(row,p,key,fields,idx);
                table.printRecord(row.toArray());
            }
        }
        int far=0,ties=0,background=0;
        Set<String> ids=new HashSet<>();
        Query q=new Query(1);
        String[] columns=header(true,fields,idx);
        try (var table=open(spots.path(),"spot","x","y");var result=output(out,"spots.tsv",columns)) {
            for (var rec:table) {
                String id=field(rec,"spot");
                if (!ids.add(id)) throw new IOException("Duplicate spot ID "+id);
                double x=number(field(rec,"x"),"x"),y=number(field(rec,"y"),"y");
                double u=x/spotPpm,v=y/spotPpm;
                if (!(Math.abs(u)<1e150 && Math.abs(v)<1e150)) throw new IOException("Check spot scale and coordinates");
                q.search(all,u,v);
                double distance=q.mean();
                var row=new ArrayList<Object>(List.of(id,x,y,distance));
                Point p=q.nearest;
                if (distance>=max) {
                    row.add("too_far");
                    far++;
                    while (row.size()<columns.length) row.add("");
                } else {
                    boolean excluded=p.a==bg || p.b==bg;
                    if (excluded) background++;
                    if (q.tied) ties++;
                    row.add(excluded?"background":q.tied?"tie":"mapped");
                    values(row,p,key,fields,idx);
                }
                result.printRecord(row.toArray());
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one spot");
        if (far==ids.size()) throw new IOException("All spots beyond the distance limit. Check the origin, scales and limit");
        if (far>0) warnings.add(far+" distant spots have no transferred annotations. Check the distance limit.");
        if (ties>0) warnings.add(ties+" nearest-neighbour ties used the lowest grid index. SciPy tie choices may differ.");
        if (background>0) warnings.add(background+" spots hit an excluded value. Omit these spots from tissue summaries.");
        a.check();
        b.check();
        legend.check();
        spots.check();
        manifest.put("level0_sha256",a.sha256());
        manifest.put("level1_sha256",b.sha256());
        manifest.put("labels_sha256",legend.sha256());
        manifest.put("spots_sha256",spots.sha256());
        manifest.put("grid_points",points.size());
        manifest.put("spots",ids.size());
        manifest.put("too_far",far);
        manifest.put("ties",ties);
        manifest.put("background_spots",background);
        manifest.put("median",mode);
        manifest.put("radius_pixels",r);
        manifest.put("max_distance_um",max);
        manifest.put("image_ppm",ppm);
        manifest.put("spot_ppm",spotPpm);
        manifest.put("background_value",bg);
        manifest.put("small_groups",small);
        manifest.put("axis",opts.getOrDefault("axis","none"));
    }
}
