/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVPrinter;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R016. Isotropic voxel morphometry of a prepared region and its labelled objects. */
final class MicroCtCli {
    private MicroCtCli() {}
    private static final String HELP="""
            micro-ct cortical|trabecular --input labels.u8 --dims X,Y,Z --voxel-um SIZE --out NEW
              [--density calibrated.f32] [--threshold MG_HA_PER_CM3] [--radii euclidean|integer]
            micro-ct compare --input objects.tsv --other objects.tsv --type canal|lacuna --out NEW
              [--permutations 9999] [--seed 1]
            One isotropic region per run. Binary files use x fastest. Density is little-endian float32.
            Labels 0 outside, 1 bone, 2 internal void. Cortical only 3 marrow, 4 canal, 5 lacuna.
            The optional density threshold reclassifies labels 1 and 2. No scanner reconstruction.
            SKIP3 restore missing files. FAIL2 check dimensions, labels and calibration.
            See docs/literature/micro-ct.md for digital thickness and interpretation limits.""";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.println(HELP); return 0; }
        try {
            var keys=switch (args[0]) {
                case "trabecular","cortical" -> Set.of("input","dims","voxel-um","density","threshold","radii","out");
                case "compare" -> Set.of("input","other","type","permutations","seed","out");
                default -> throw new IOException("Select cortical, trabecular or compare");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("micro-ct",args[0],opts,out,err,(dir,m,w)->{
                if (args[0].equals("compare")) compare(opts,dir,m,w);
                else measure(opts,args[0].equals("cortical"),dir,m,w);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See micro-ct --help.");
            return 2;
        }
    }

    private static CSVPrinter report(Path dir,String file,String... columns) throws IOException {
        var csv=CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve(file+".tsv")));
        csv.printRecord((Object[])columns);
        return csv;
    }

    private static void measure(Map<String,String> opts,boolean cortical,Path dir,
                                Map<String,Object> m,List<String> warn) throws Exception {
        Pin input=input(opts,"input");
        String[] shape=FollowupSupport.required(opts,"dims").split(",",-1);
        if (shape.length!=3) throw new IOException("Use --dims X,Y,Z");
        int x=positive(shape[0],"X"), y=positive(shape[1],"Y"), z=positive(shape[2],"Z");
        int plane=Math.multiplyExact(x,y), n=Math.multiplyExact(plane,z);
        double pitch=number(FollowupSupport.required(opts,"voxel-um"),"voxel-um");
        double volume=pitch*pitch*pitch;
        if (!(volume>0 && Double.isFinite(n*volume))) throw new IOException("Use a positive physical voxel size");
        String radii=opts.getOrDefault("radii","euclidean");
        if (!Set.of("euclidean","integer").contains(radii)) throw new IOException("Choose euclidean or integer radii");
        Pin density=opts.containsKey("density")?input(opts,"density"):null;
        Double threshold=opts.containsKey("threshold")?number(opts.get("threshold"),"threshold"):null;
        if (threshold!=null && density==null) throw new IOException("--threshold needs --density");
        if (Files.size(input.path())!=n || (density!=null && Files.size(density.path())!=4L*n))
            throw new IOException("Verify --dims. Supply one label byte and, if provided, one float per voxel");
        int longest=Math.max(x,Math.max(y,z));
        if (10L*n+20L*longest>Runtime.getRuntime().maxMemory())
            throw new IOException("Insufficient Java heap. Use a larger -Xmx or a smaller prepared region");
        byte[] labels=Files.readAllBytes(input.path());
        input.check();
        m.put("labels_sha256",input.sha256());
        m.put("dimensions_xyz",List.of(x,y,z));
        m.put("voxel_um",pitch);
        m.put("radii",radii);
        if (density!=null) m.put("density_sha256",density.sha256());
        if (threshold!=null) m.put("threshold_mg_ha_per_cm3",threshold);
        int[] totals=new int[6];
        double tissueSum=0,boneSum=0;
        int edge=0;
        try (var values=density==null?null:new DataInputStream(new BufferedInputStream(Files.newInputStream(density.path())))) {
            for (int i=0;i<n;i++) {
                int code=labels[i];
                if (code<0 || code>(cortical?5:2)) throw new IOException("Invalid compartment label at voxel "+i);
                double value=values==null?0:Float.intBitsToFloat(Integer.reverseBytes(values.readInt()));
                if (!Double.isFinite(value)) throw new IOException("Nonfinite density at voxel "+i);
                if (threshold!=null) {
                    if (code==1 || code==2) labels[i]=(byte)(code=value>=threshold?1:2);
                    if (code>=4 && value>=threshold) throw new IOException("Labelled pore above bone threshold at voxel "+i);
                }
                totals[code]++;
                if (code==0 || code==3) continue;
                tissueSum+=value;
                if (code==1) boneSum+=value;
                if (i<plane || i>=n-plane || i%x==0 || i%x==x-1 || i/x%y==0 || i/x%y==y-1) edge++;
            }
        }
        if (density!=null) density.check();
        int tissue=n-totals[0]-totals[3], bone=totals[1];
        if (tissue==0 || bone==0) throw new IOException("No bone in the region. Check labels and threshold");
        m.put("compartment_edge_voxels",edge);
        warn.add("Digital sphere diameters depend on resolution and cropped boundaries. Inspect the region and voxel calibration.");
        var calc=new Distances(x,y,z,n,radii.equals("integer"));
        try (var stats=report(dir,"metrics","metric","value","unit");
             var hist=report(dir,"diameters","metric","radius_squared_voxels","diameter_um","voxels")) {
            stats.printRecord("TV",tissue*volume,"um3");
            stats.printRecord("BV",bone*volume,"um3");
            stats.printRecord("BV/TV",(double)bone/tissue,"fraction");
            double thickness=calc.mean(labels,1,pitch,cortical?"Ct.Th":"Tb.Th",hist);
            stats.printRecord(cortical?"Ct.Th":"Tb.Th",thickness,"um");
            if (density!=null) {
                stats.printRecord(cortical?"Ct.BMD":"Tb.BMD",tissueSum/tissue,"mg_HA_per_cm3");
                stats.printRecord(cortical?"Ct.TMD":"Tb.TMD",boneSum/bone,"mg_HA_per_cm3");
            } else warn.add("Density omitted. Supply calibrated --density to report BMD and TMD.");
            if (cortical) {
                stats.printRecord("Ct.Po",(double)(tissue-bone)/tissue,"fraction");
                if (totals[4]>0) stats.printRecord("canal_diameter",calc.mean(labels,4,pitch,"canal_diameter",hist),"um");
                else warn.add("No labelled canals. Canal diameter unavailable.");
                double sum=0;
                int measured=0;
                try (var slices=report(dir,"slices","z","marrow_voxels","area_um2","equivalent_diameter_um")) {
                    for (int k=0;k<z;k++) {
                        int marrow=0;
                        for (int j=k*plane;j<(k+1)*plane;j++) if (labels[j]==3) marrow++;
                        double area=marrow*pitch*pitch, d=2*Math.sqrt(area/Math.PI);
                        slices.printRecord(k,marrow,area,marrow==0?"NA":Double.toString(d));
                        if (marrow>0) { sum+=d; measured++; }
                    }
                }
                if (measured>0) stats.printRecord("endosteal_equivalent_diameter",sum/measured,"um");
                if (measured<z) warn.add((z-measured)+" slices without labelled marrow excluded from equivalent diameter.");
                try (var objects=report(dir,"objects","type","id","voxels","volume_um3","touches_frame")) {
                    stats.printRecord("canals",calc.objects(labels,4,volume,objects),"count");
                    stats.printRecord("lacunae",calc.objects(labels,5,volume,objects),"count");
                }
            } else {
                if (totals[2]>0) stats.printRecord("Tb.Sp",calc.mean(labels,2,pitch,"Tb.Sp",hist),"um");
                else warn.add("No internal voids. Trabecular separation unavailable.");
                stats.printRecord("Tb.N_plate",(double)bone/tissue*1000/thickness,"per_mm");
                warn.add("Tb.N_plate uses the parallel-plate assumption. Direct scanner Tb.N is not established.");
            }
        }
    }

    /** Separable squared Euclidean transform followed by exact, strict-radius ball coverage. */
    private static final class Distances {
        final int x,y,z,plane;
        final boolean integer;
        final int[] distance,largest,line,centres;
        final double[] cuts;

        Distances(int x,int y,int z,int n,boolean integer) {
            this.x=x; this.y=y; this.z=z; plane=x*y; this.integer=integer;
            distance=new int[n]; largest=new int[n];
            int length=Math.max(x,Math.max(y,z));
            line=new int[length]; centres=new int[length]; cuts=new double[length];
        }

        private void transform(int start,int step,int length) {
            // Lower envelope of parabolas f(i) + (q-i)^2.
            int last=-1;
            for (int j=0;j<length;j++) {
                int value=line[j]=distance[start+j*step];
                if (value==Integer.MAX_VALUE) continue;
                double crossing=Double.NEGATIVE_INFINITY;
                while (last>=0) {
                    int i=centres[last];
                    crossing=((double)value-line[i])/(2.0*(j-i))+.5*((double)i+j);
                    if (crossing>cuts[last]) break;
                    last--;
                }
                centres[++last]=j;
                cuts[last]=crossing;
            }
            if (last<0) return;
            int at=0;
            for (int j=0;j<length;j++) {
                while (at<last && cuts[at+1]<j) at++;
                int i=centres[at];
                long dx=j-i;
                distance[start+j*step]=(int)Math.min(Integer.MAX_VALUE,line[i]+dx*dx);
            }
        }

        private void radii(byte[] labels,int target) {
            for (int i=0;i<labels.length;i++) distance[i]=labels[i]==target?Integer.MAX_VALUE:0;
            for (int i=0;i<labels.length;i+=x) transform(i,1,x);
            for (int k=0;k<z;k++) for (int i=0;i<x;i++) transform(k*plane+i,x,y);
            for (int i=0;i<plane;i++) transform(i,plane,z);
            // One layer of exterior voxel centres closes all six faces.
            for (int i=0;i<labels.length;i++) {
                if (distance[i]==0) continue;
                int a=i%x,b=i/x%y,c=i/plane;
                int edge=Math.min(Math.min(a+1,x-a),Math.min(Math.min(b+1,y-b),Math.min(c+1,z-c)));
                int d=Math.min(distance[i],edge*edge);
                if (integer) { int r=(int)Math.sqrt(d); d=r*r; }
                distance[i]=d;
            }
        }

        private static boolean contained(int r2,int adjacent) {
            // A unit-spaced neighbour with radius at least r+1 covers this entire sphere.
            long delta=(long)adjacent-r2-1;
            return delta>=0 && delta*delta>=4L*r2;
        }

        double mean(byte[] labels,int target,double pitch,String name,CSVPrinter hist) throws IOException {
            radii(labels,target);
            Arrays.fill(largest,0);
            int max=0;
            for (int i=0;i<labels.length;i++) {
                int r2=distance[i];
                if (r2==0) continue;
                max=Math.max(max,r2);
                if (r2==1) { if (largest[i]==0) largest[i]=1; continue; }
                // Radius > 1 guarantees all six neighbours are inside the frame.
                if (contained(r2,distance[i-1]) || contained(r2,distance[i+1])
                        || contained(r2,distance[i-x]) || contained(r2,distance[i+x])
                        || contained(r2,distance[i-plane]) || contained(r2,distance[i+plane])) continue;
                int extent=(int)Math.sqrt(r2-1);
                for (int c=-extent;c<=extent;c++) {
                    int yz=r2-1-c*c;
                    int reach=(int)Math.sqrt(yz);
                    for (int b=-reach;b<=reach;b++) {
                        int span=(int)Math.sqrt(yz-b*b), mid=i+c*plane+b*x;
                        for (int j=mid-span;j<=mid+span;j++) if (largest[j]<r2) largest[j]=r2;
                    }
                }
            }
            int[] bins=new int[max+1];
            for (int d:largest) bins[d]++;
            double sum=0;
            for (int i=1;i<=max;i++) if (bins[i]>0) {
                double diameter=2*pitch*Math.sqrt(i);
                hist.printRecord(name,i,diameter,bins[i]);
                sum+=bins[i]*diameter;
            }
            return sum/(labels.length-bins[0]);
        }

        int objects(byte[] labels,int target,double volume,CSVPrinter out) throws IOException {
            // Reuse the transform workspace as a breadth-first queue after all measurements.
            int count=0;
            for (int i=0;i<labels.length;i++) {
                if (labels[i]!=target) continue;
                boolean edge=false;
                int end=1;
                distance[0]=i;
                labels[i]=0;
                for (int j=0;j<end;j++) {
                    int v=distance[j],a=v%x,b=v/x%y,c=v/plane;
                    if (a==0 || a==x-1 || b==0 || b==y-1 || c==0 || c==z-1) edge=true;
                    for (int k=Math.max(0,c-1);k<=Math.min(z-1,c+1);k++)
                        for (int h=Math.max(0,b-1);h<=Math.min(y-1,b+1);h++)
                            for (int l=Math.max(0,a-1);l<=Math.min(x-1,a+1);l++) {
                                int next=k*plane+h*x+l;
                                if (labels[next]==target) {
                                    labels[next]=0;
                                    distance[end++]=next;
                                }
                            }
                }
                out.printRecord(target==4?"canal":"lacuna",++count,end,end*volume,edge);
            }
            return count;
        }
    }

    private record ObjectVolume(double volume,boolean first) {}

    private static void collect(Pin file,String type,boolean first,List<ObjectVolume> rows) throws IOException {
        try (var csv=open(file.path(),"type","volume_um3")) {
            for (var record:csv) {
                String label=field(record,"type");
                if (!Set.of("canal","lacuna").contains(label)) throw new IOException("Unknown object type");
                double value=number(field(record,"volume_um3"),"volume_um3");
                if (!(value>0)) throw new IOException("Use positive object volumes");
                if (label.equals(type)) rows.add(new ObjectVolume(value,first));
            }
        }
        file.check();
    }

    private static long discrepancy(List<ObjectVolume> sorted,boolean[] first,int n) {
        long largest=0, a=0;
        for (int i=0;i<first.length;i++) {
            if (first[i]) a++;
            if (i+1==first.length || sorted.get(i).volume!=sorted.get(i+1).volume)
                largest=Math.max(largest,Math.abs(a*first.length-(long)(i+1)*n));
        }
        return largest;
    }

    private static void compare(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warn)
            throws Exception {
        Pin first=input(opts,"input"), second=input(opts,"other");
        String type=FollowupSupport.required(opts,"type");
        if (!Set.of("canal","lacuna").contains(type)) throw new IOException("Select canal or lacuna");
        int iterations=positive(opts.getOrDefault("permutations","9999"),"permutations");
        int seed=FollowupSupport.integer(opts,"seed",1,0,Integer.MAX_VALUE);
        var pooled=new ArrayList<ObjectVolume>();
        collect(first,type,true,pooled);
        int n=pooled.size();
        collect(second,type,false,pooled);
        int other=pooled.size()-n;
        if (n==0 || other==0) throw new IOException("Need matching objects in both samples");
        pooled.sort(Comparator.comparingDouble(ObjectVolume::volume));
        boolean[] membership=new boolean[pooled.size()];
        for (int i=0;i<membership.length;i++) membership[i]=pooled.get(i).first;
        long observed=discrepancy(pooled,membership,n);
        Random random=new Random(seed);
        long extreme=0;
        for (int i=0;i<iterations;i++) {
            for (int j=membership.length-1;j>0;j--) {
                int k=random.nextInt(j+1);
                boolean tmp=membership[j];
                membership[j]=membership[k];
                membership[k]=tmp;
            }
            if (discrepancy(pooled,membership,n)>=observed) extreme++;
        }
        try (var out=report(dir,"comparison","type","n1","n2","ks_d","permutations","seed","extreme","p_permutation")) {
            out.printRecord(type,n,other,(double)observed/((long)n*other),iterations,seed,extreme,
                    (extreme+1.0)/(iterations+1.0));
        }
        m.put("input_sha256",first.sha256());
        m.put("other_sha256",second.sha256());
        warn.add("Object-level label permutations assume exchangeability. Objects from the same animal may be dependent. "
                +"Use this comparison descriptively and retain animal-level replication.");
    }
}
