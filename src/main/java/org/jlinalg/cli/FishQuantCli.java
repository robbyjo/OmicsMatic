/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import org.apache.commons.math3.special.Erf;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P163 thresholded candidate localization. Free lateral and axial widths with integrated voxel intensities. */
final class FishQuantCli {
    private FishQuantCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    fish-quant fit --stack RAW.tif --spots CANDIDATES.tsv --out NEW
                      --xy-nm N --z-nm N --radius-xy N --radius-z N
                      --sigma-xy-nm MIN,START,MAX --sigma-z-nm MIN,START,MAX
                      Use raw single-channel TIFF pages in Z order and thresholded candidate
                      id,x,y,z TSV columns (one-based column,row,page). Radii are in voxels.
                      Check fits.tsv for centers in nm from voxel (1,1,1) and fit diagnostics.
                      SKIP3 missing file. FAIL2 invalid data or fit. See docs/literature/fish-quant.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("fit")) throw new IOException("Select fit");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("stack","spots","out","xy-nm","z-nm","radius-xy","radius-z","sigma-xy-nm","sigma-z-nm"));
            return VariantScoreAnalysis.execute("fish-quant","fit",opt,out,err,(d,m,w)->execute(opt,d,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check fish-quant --help.");
            return 2;
        }
    }

    record Width(double min,double start,double max) {}
    static Width width(String text,String key,double unit) throws IOException {
        String[] t=text.split(",",-1);
        if (t.length!=3) throw new IOException("Supply "+key+" as MIN,START,MAX");
        double lo=number(t[0],key)/unit, start=number(t[1],key)/unit, hi=number(t[2],key)/unit;
        if (!(lo>0 && lo<=start && start<=hi && lo<hi && Double.isFinite(hi)))
            throw new IOException("Use ordered, positive, nondegenerate bounds for "+key);
        return new Width(lo,start,hi);
    }

    record Stack(int nx,int ny,double[][] planes) {}
    static Stack read(Path path) throws IOException {
        try (var stream=ImageIO.createImageInputStream(path.toFile())) {
            if (stream==null) throw new IOException("Cannot read "+path);
            var readers=ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Supply a TIFF stack");
            var reader=readers.next();
            try {
                if (!Set.of("tif","tiff").contains(reader.getFormatName().toLowerCase(Locale.ROOT)))
                    throw new IOException("Supply a TIFF stack");
                reader.setInput(stream);
                int nz=reader.getNumImages(true), nx=reader.getWidth(0), ny=reader.getHeight(0);
                if (nz<3) throw new IOException("Supply at least three Z planes");
                int n=Math.multiplyExact(nx,ny);
                double[][] planes=new double[nz][];
                int bits=0;
                for (int k=0;k<nz;k++) {
                    var tags=TIFFDirectory.createFromMetadata(reader.getImageMetadata(k));
                    int b=tags.getTIFFField(258).getAsInt(0);
                    if (reader.getWidth(k)!=nx || reader.getHeight(k)!=ny || (k>0 && bits!=b)
                            || (b!=8 && b!=16) || tags.getTIFFField(262).getAsInt(0)!=1
                            || (tags.containsTIFFField(277) && tags.getTIFFField(277).getAsInt(0)!=1)
                            || (tags.containsTIFFField(339) && tags.getTIFFField(339).getAsInt(0)!=1)
                            || (tags.containsTIFFField(274) && tags.getTIFFField(274).getAsInt(0)!=1))
                        throw new IOException("Use aligned top-left single-channel BlackIsZero unsigned 8/16-bit planes");
                    bits=b;
                    var raster=reader.read(k).getRaster();
                    if (raster.getNumBands()!=1) throw new IOException("Use a single grayscale channel");
                    planes[k]=raster.getSamples(0,0,nx,ny,0,new double[n]);
                }
                return new Stack(nx,ny,planes);
            } finally {reader.dispose();}
        }
    }

    // Coordinates and widths are scaled to pixels. The average over one pixel has unit interval.
    record Integral(double value,double dCenter,double dWidth) {}
    static Integral integral(double delta,double sigma) {
        double a=delta-.5,b=delta+.5,denom=Math.sqrt(2)*sigma;
        double value=sigma*Math.sqrt(Math.PI/2)*Erf.erf(a/denom,b/denom);
        double ea=Math.exp(-.5*(a/sigma)*(a/sigma)),eb=Math.exp(-.5*(b/sigma)*(b/sigma));
        return new Integral(value,ea-eb,(value+a*ea-b*eb)/sigma);
    }
    private static Integral[] axis(int n,double center,double sigma) {
        Integral[] a=new Integral[n];
        for (int i=0;i<n;i++) a[i]=integral(i-center,sigma);
        return a;
    }
    record Crop(int nx,int ny,int nz,double[] pixels) {}
    record Step(double rss,double[][] h,double[] g) {}
    // Form J'J and J'(observed-predicted) in one pass without keeping a full Jacobian.
    static Step evaluate(Crop c,double[] p) {
        Integral[] u=axis(c.nx,p[2],p[0]),v=axis(c.ny,p[3],p[0]),w=axis(c.nz,p[4],p[1]);
        double[][] h=new double[7][7];
        double[] g=new double[7],j=new double[7];
        int at=0;
        double rss=0;
        for (Integral z:w) for (Integral y:v) for (Integral x:u) {
            double xy=x.value*y.value, yz=y.value*z.value, xz=x.value*z.value;
            j[0]=p[5]*(x.dWidth*yz+y.dWidth*xz);
            j[1]=p[5]*z.dWidth*xy;
            j[2]=p[5]*x.dCenter*yz;
            j[3]=p[5]*y.dCenter*xz;
            j[4]=p[5]*z.dCenter*xy;
            j[5]=xy*z.value;
            j[6]=1;
            double residual=c.pixels[at++]-p[5]*j[5]-p[6];
            rss+=residual*residual;
            for (int a=0;a<7;a++) {
                g[a]+=residual*j[a];
                for (int b=0;b<=a;b++) h[a][b]+=j[a]*j[b];
            }
        }
        for(int i=0;i<7;i++) for(int k=i+1;k<7;k++) h[i][k]=h[k][i];
        return new Step(rss,h,g);
    }

    record Fit(double[] p,double[] centroid,double rss,int iterations,boolean atBound) {}
    static Fit fit(Crop c,Width lateral,Width axial) throws IOException {
        double[] center=new double[3];
        double total=0,min=Double.POSITIVE_INFINITY,max=0;
        int n=0;
        for(int k=0;k<c.nz;k++) for(int y=0;y<c.ny;y++) for(int x=0;x<c.nx;x++) {
            double a=c.pixels[n++];
            min=Math.min(min,a); max=Math.max(max,a);
            total+=a;
            center[0]+=a*x; center[1]+=a*y; center[2]+=a*k;
        }
        if (!(max>min)) throw new IOException("Flat crop. Check the thresholded candidate and raw stack");
        for(int i=0;i<3;i++) center[i]/=total;
        double bg=min>0?min:1;
        double[] p={lateral.start,axial.start,center[0],center[1],center[2],max-bg,bg};
        double inf=Double.POSITIVE_INFINITY;
        double[] low={lateral.min,axial.min,-inf,-inf,-inf,0,0};
        double[] high={lateral.max,axial.max,inf,inf,inf,inf,inf};
        double damping=1e-3;
        Step step=evaluate(c,p);
        for(int it=0;it<=100;it++) {
            double[] scale=new double[7],g=new double[7];
            double[][] h=new double[7][7];
            double gradient=0;
            boolean atBound=false;
            for(int i=0;i<7;i++) {
                atBound|=p[i]==low[i] || p[i]==high[i];
                boolean active=(p[i]<=low[i] && step.g[i]<0) || (p[i]>=high[i] && step.g[i]>0);
                scale[i]=active?0:1/Math.sqrt(Math.max(1e-24,step.h[i][i]));
                g[i]=step.g[i]*scale[i];
                gradient=Math.max(gradient,Math.abs(g[i]));
            }
            if (gradient<=1e-7*Math.max(1,Math.sqrt(step.rss))) {
                if (!(p[5]>0 && Double.isFinite(step.rss)) || step.h[5][5]<1e-20)
                    throw new IOException("Unidentifiable peak. Review the candidate and starting widths");
                return new Fit(p,center,step.rss,it,atBound);
            }
            if (it==100) break;
            for(int i=0;i<7;i++) for(int j=0;j<7;j++)
                h[i][j]=scale[i]*scale[j]*step.h[i][j]+(i==j?damping:0);
            var solver=new CholeskyDecomposition(new Array2DRowRealMatrix(h,false)).getSolver();
            var change=solver.solve(new ArrayRealVector(g,false));
            double[] next=p.clone();
            for(int i=0;i<7;i++)
                next[i]=Math.max(low[i],Math.min(high[i],p[i]+scale[i]*change.getEntry(i)));
            Step trial=evaluate(c,next);
            if (trial.rss<step.rss) {
                step=trial; p=next;
                damping=Math.max(1e-9,damping/3);
            } else damping*=10;
        }
        throw new IOException("Fit failed to converge within 100 iterations. Review the crop and width range");
    }

    private static void execute(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> warnings)
            throws Exception {
        var image=input(opt,"stack");
        var spots=input(opt,"spots");
        double xy=number(FollowupSupport.required(opt,"xy-nm"),"xy-nm");
        double dz=number(FollowupSupport.required(opt,"z-nm"),"z-nm");
        if (xy<=0 || dz<=0) throw new IOException("Use positive pixel and page spacings");
        var lateral=width(FollowupSupport.required(opt,"sigma-xy-nm"),"sigma-xy-nm",xy);
        var axial=width(FollowupSupport.required(opt,"sigma-z-nm"),"sigma-z-nm",dz);
        int r=positive(FollowupSupport.required(opt,"radius-xy"),"radius-xy");
        int rz=positive(FollowupSupport.required(opt,"radius-z"),"radius-z");
        var a=read(image.path());
        int nz=a.planes.length;
        if (r>=Math.min(a.nx,a.ny) || rz>=nz || !Double.isFinite(xy*Math.max(a.nx,a.ny)) || !Double.isFinite(dz*nz))
            throw new IOException("Check crop radii and physical spacings against stack dimensions");
        Set<String> ids=new HashSet<>();
        int clipped=0,outside=0,limited=0;
        try (var rows=open(spots.path(),"id","x","y","z");
             var fits=output(dir,"fits.tsv","id","x_nm","y_nm","z_nm","sigma_xy_nm","sigma_z_nm",
                     "amplitude","background","rss","centroid_x_nm","centroid_y_nm","centroid_z_nm",
                     "iterations","at_bound","clipped","outside_crop","voxels")) {
            for(var row:rows) {
                String id=field(row,"id");
                if(!ids.add(id)) throw new IOException("Duplicate candidate id "+id);
                int x=positive(field(row,"x"),"x")-1,y=positive(field(row,"y"),"y")-1,
                        z=positive(field(row,"z"),"z")-1;
                if (x>=a.nx || y>=a.ny || z>=nz) throw new IOException("Candidate outside stack "+id);
                int x0=Math.max(0,x-r),y0=Math.max(0,y-r),z0=Math.max(0,z-rz);
                int nx=Math.min(a.nx-x,r+1)+x-x0, ny=Math.min(a.ny-y,r+1)+y-y0;
                int depth=Math.min(nz-z,rz+1)+z-z0;
                if (nx!=ny || nx<3 || depth<3)
                    throw new IOException("Supply a square XY crop with at least three voxels per axis for "+id);
                boolean cut=nx!=2*r+1 || depth!=2*rz+1;
                double[] pixels=new double[Math.multiplyExact(Math.multiplyExact(nx,ny),depth)];
                for(int k=0;k<depth;k++) for(int j=0;j<ny;j++)
                    System.arraycopy(a.planes[z0+k],(y0+j)*a.nx+x0,pixels,(k*ny+j)*nx,nx);
                Fit f;
                try {f=fit(new Crop(nx,ny,depth,pixels),lateral,axial);}
                catch(IOException e) {throw new IOException("Candidate "+id+". "+e.getMessage(),e);}
                double[] p=f.p,b=f.centroid;
                boolean out=p[2]<0 || p[2]>nx-1 || p[3]<0 || p[3]>ny-1 || p[4]<0 || p[4]>depth-1;
                if(out) outside++;
                if(cut) clipped++;
                if(f.atBound) limited++;
                double[] nm={(x0+p[2])*xy,(y0+p[3])*xy,(z0+p[4])*dz,p[0]*xy,p[1]*dz};
                for (double d:nm) if(!Double.isFinite(d)) throw new IOException("Nonfinite fit for "+id);
                fits.printRecord(id,nm[0],nm[1],nm[2],nm[3],nm[4],p[5],p[6],f.rss,
                        (x0+b[0])*xy,(y0+b[1])*xy,(z0+b[2])*dz,f.iterations,f.atBound,cut,out,pixels.length);
            }
        }
        if(ids.isEmpty()) throw new IOException("Supply at least one candidate");
        image.check();spots.check();
        m.put("stack_sha256",image.sha256());m.put("spots_sha256",spots.sha256());
        m.put("dimensions_xyz",List.of(a.nx,a.ny,nz));m.put("candidates",ids.size());
        m.put("solver","Java bounded damped least squares, integrated voxels, sigma_free_xz");
        if(clipped>0) warnings.add("Review "+clipped+" boundary-clipped fits.");
        if(limited>0) warnings.add("Review "+limited+" fits at parameter bounds.");
        if(outside>0) warnings.add("Review "+outside+" centers outside their crops. Check candidate identity.");
        warnings.add("Review residuals and widths before interpreting counts. One fitted peak per supplied candidate.");
    }
}
