/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Unweighted linear mediator and outcome models without an exposure by mediator interaction. */
final class StudyMediation {
    private StudyMediation() {}

    // R 4.x set.seed initialization and sample.int rejection sampling for ordinary boot.
    static final class BootstrapRng {
        private final int[] state=new int[624];
        private int cursor=624;
        BootstrapRng(int seed) {
            for (int i=0;i<51;i++) seed=69069*seed+1;
            for (int i=0;i<624;i++) state[i]=seed=69069*seed+1;
        }
        private int next16() {
            if (cursor==624) {
                for (int j=0;j<624;j++) {
                    int y=(state[j]&0x80000000)|(state[(j+1)%624]&0x7fffffff);
                    state[j]=state[(j+397)%624]^(y>>>1)^((y&1)==1 ? 0x9908b0df : 0);
                }
                cursor=0;
            }
            int v=state[cursor++];
            v^=v>>>11;
            v^=(v<<7)&0x9d2c5680;
            v^=(v<<15)&0xefc60000;
            return (v^(v>>>18))>>>16;
        }
        int index(int n) {
            int bits=32-Integer.numberOfLeadingZeros(n-1);
            int x;
            do {
                x=next16();
                if (bits>=16) x=(x<<16)|next16();
                x&=(1<<bits)-1;
            } while (x>=n);
            return x;
        }
    }

    private static double[] fit(StudyStatsTable table,int[] sample,double contrast) throws IOException {
        int n=table.rows(),p=table.names().size();
        double[][] x=new double[n][p];
        double[] y=new double[n];
        for (int i=0;i<n;i++) {
            int k=sample==null?i:sample[i];
            x[i][0]=1;
            x[i][1]=table.column(1)[k];
            for (int j=3;j<p;j++) x[i][j-1]=table.column(j)[k];
            x[i][p-1]=table.column(2)[k];
            y[i]=table.column(0)[k];
        }
        // The first p-1 columns span the mediator design. The final column
        // is the measured mediator. One QR decomposition solves both fits.
        RealMatrix design=new Array2DRowRealMatrix(x,false);
        var qr=new QRDecomposition(design);
        RealMatrix upper=qr.getR();
        for (int j=0;j<p;j++)
            if (!(Math.abs(upper.getEntry(j,j))>1e-10*design.getColumnVector(j).getNorm()))
                throw new IOException("Rank deficient regression. Check sparse or collinear columns");
        var mediator=upper.getSubMatrix(0,p-2,0,p-2);
        var coef=upper.getColumnVector(p-1).getSubVector(0,p-1);
        MatrixUtils.solveUpperTriangularSystem(mediator,coef);
        var outcome=qr.getSolver().solve(new ArrayRealVector(y,false));
        double indirect=contrast*coef.getEntry(1)*outcome.getEntry(p-1);
        double direct=contrast*outcome.getEntry(1);
        double total=direct+indirect;
        double[] effects={indirect,direct,total,indirect/total};
        for (double z:effects) if (!Double.isFinite(z))
            throw new IOException("Undefined mediated proportion or nonfinite effect. Check totals and scales");
        return effects;
    }

    private static double percentile(double[] x,double p) {
        double a=p*(x.length-1);
        int i=(int)a;
        return x[i]+(a-i)*(x[i+1]-x[i]);
    }

    static void run(Path path,Path dir,Map<String,String> opts,Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int b=positive(opts.getOrDefault("sims","500"),"sims");
        int seed=positive(opts.getOrDefault("seed","1998"),"seed");
        double control=number(opts.getOrDefault("control","0"),"control");
        double treatment=number(opts.getOrDefault("treat","1"),"treat");
        if (control==treatment || b<2) throw new IOException("Use a nonzero contrast and at least two bootstrap draws");
        var args=new HashMap<>(opts);
        args.put("add","exposure,mediator");
        args.put("outcome","outcome");
        StudyStatsTable t=StudyStatsTable.read(path,args,"compare");
        int n=t.rows();
        if (n<=t.names().size()) throw new IOException("Need more observations than fitted coefficients");
        var observed=fit(t,null,treatment-control);
        // Draw in column-major order as in boot::boot. Read bounded blocks from disk.
        var rng=new BootstrapRng(seed);
        var draws=new double[4][b];
        Path indices=dir.resolve("bootstrap-index.bin");
        try {
            try (var bin=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(indices)))) {
                for (int i=0;i<n;i++) for (int j=0;j<b;j++) bin.writeInt(rng.index(n));
            }
            int batch=Math.max(1,Math.min(b,4_000_000/n));
            int[][] sample=new int[batch][n];
            try (var file=new RandomAccessFile(indices.toFile(),"r");
                 var writer=Files.newBufferedWriter(dir.resolve("draws.tsv"))) {
                writer.write("draw\tindirect\tdirect\ttotal\tproportion\n");
                var buf=java.nio.ByteBuffer.allocate(batch*4);
                for (int first=0;first<b;) {
                    int size=Math.min(batch,b-first);
                    for (int i=0;i<n;i++) {
                        file.seek(((long)i*b+first)*4);
                        file.readFully(buf.array(),0,size*4);
                        buf.rewind();
                        for (int k=0;k<size;k++) sample[k][i]=buf.getInt();
                    }
                    for (int k=0;k<size;k++) {
                        int j=first+k;
                        double[] v;
                        try {v=fit(t,sample[k],treatment-control);}
                        catch(IOException e) {throw new IOException("Bootstrap draw "+(j+1)+". "+e.getMessage(),e);}
                        writer.write(Integer.toString(j+1));
                        for (int a=0;a<4;a++) {
                            draws[a][j]=v[a];
                            writer.write("\t"+v[a]);
                        }
                        writer.newLine();
                    }
                    first+=size;
                }
            }
        } finally {Files.deleteIfExists(indices);}
        String[] labels={"indirect","direct","total","proportion"};
        try (var out=Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            out.write("effect\testimate\tlower_95\tupper_95\tp\n");
            for (int j=0;j<4;j++) {
                double[] x=draws[j];
                Arrays.sort(x);
                long pos=Arrays.stream(x).filter(v -> v>0).count();
                long neg=Arrays.stream(x).filter(v -> v<0).count();
                double p=observed[j]==0 ? 1 : 2.0*Math.min(pos,neg)/b;
                double lo=percentile(x,0.025),hi=percentile(x,0.975);
                if (j==2 && lo<=0 && hi>=0)
                    warnings.add("The total-effect interval includes zero. The proportion mediated can be unstable or outside [0,1].");
                out.write(labels[j]+"\t"+observed[j]+"\t"+lo+"\t"+hi+"\t"+p+"\n");
            }
        }
        warnings.add("Linear models with shared covariates and no interaction. Assess causal assumptions separately. P values are unadjusted bootstrap sign frequencies and can be zero.");
        manifest.put("rows",n);
        manifest.put("seed",seed);
        manifest.put("sims",b);
        manifest.put("treatment",treatment);
        manifest.put("control",control);
        manifest.put("bootstrap","Ordinary nonparametric pairs, R 4.x Mersenne-Twister and rejection sampling, type 7 percentiles");
    }
}
