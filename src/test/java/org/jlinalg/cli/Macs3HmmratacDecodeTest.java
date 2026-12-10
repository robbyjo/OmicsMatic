/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import com.google.gson.Gson;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Macs3HmmratacDecodeTest {
    @TempDir Path root;
    private static final double[] PRIOR={0.6,0.3,0.1};
    private static final double[][] TRANS={{0.8,0.1,0.1},{0.1,0.7,0.2},{0.05,0.15,0.8}};
    private static final double[][] MEANS={{1,1,1,1},{2,2,2,2},{3,3,3,3}};
    private static final double[][] DATA={{1,2,1,1},{3,1,2,2},{2,3,3,2}};

    private Map<String,Object> model(String family) {
        var m=new LinkedHashMap<String,Object>();
        m.put("n_features",4); m.put("hmm_binsize",10);
        m.put("i_open_region",2); m.put("i_nucleosomal_region",1); m.put("i_background_region",0);
        m.put("startprob",PRIOR); m.put("transmat",TRANS); m.put("hmm_type",family);
        if (family.equals("poisson")) m.put("lambdas",MEANS);
        else {
            m.put("means",MEANS); m.put("covariance_type","full");
            double[][] cov={{1,0.3,0,0},{0.3,1,0,0},{0,0,1,0},{0,0,0,1}};
            m.put("covars",new double[][][]{cov,cov,cov});
        }
        return m;
    }

    private Path file(Map<String,Object> values) throws Exception {
        Path f=root.resolve("model.json");
        Files.writeString(f,new Gson().toJson(values));
        return f;
    }

    private static double density(String family,int state,double[] x) {
        double mean=state+1;
        if (family.equals("poisson")) {
            double value=1;
            for (double obs:x) value*=Math.pow(mean,obs)*Math.exp(-mean);
            return value;
        }
        double a=x[0]-mean,b=x[1]-mean,c=x[2]-mean,d=x[3]-mean;
        return Math.exp(-0.5*((a*a-0.6*a*b+b*b)/0.91+c*c+d*d));
    }

    private void exactPaths(String family) throws Exception {
        Macs3HmmModel hmm=Macs3HmmModel.read(file(model(family)));
        double[] scores=new double[9], expected=new double[9];
        for (int i=0;i<3;i++) hmm.emission(DATA[i],scores,3*i);
        hmm.posterior(scores);
        double total=0;
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) for (int c=0;c<3;c++) {
            double joint=PRIOR[a]*density(family,a,DATA[0])*TRANS[a][b]*density(family,b,DATA[1])*TRANS[b][c]*density(family,c,DATA[2]);
            expected[a]+=joint;expected[3+b]+=joint;expected[6+c]+=joint;total+=joint;
        }
        for (int i=0;i<9;i++) assertEquals(expected[i]/total,scores[i],2e-12);
    }

    @Test void fullGaussianMatchesAllStatePaths() throws Exception { exactPaths("gaussian"); }
    @Test void poissonMatchesAllStatePaths() throws Exception { exactPaths("poisson"); }

    private int run(Path m,String data,String lengths,String out) throws Exception {
        Path bins=root.resolve("bins"), lens=root.resolve("lengths");
        Files.writeString(bins,data);
        Files.writeString(lens,lengths);
        return Macs3Cli.run(new String[]{"hmmratac-decode","--model",m.toString(),"--bins",bins.toString(),
                "--lengths",lens.toString(),"--out",root.resolve(out).toString()},System.out,System.err);
    }

    @Test void independentSequencesAndStateGaps() throws Exception {
        var m=model("gaussian");
        m.remove("hmm_type");
        m.put("covariance_type","diag");
        double[] unit={1,1,1,1};
        m.put("covars",new double[][]{unit,unit,unit});
        m.put("means",new double[][]{unit,unit,unit});
        m.put("startprob",new double[]{0,0,1});
        m.put("transmat",new double[][]{{1,0,0},{1,0,0},{0,1,0}});
        String bins="b'chr1'\t10\t1\t1\t1\t1\nb'chr1'\t20\t1\t1\t1\t1\nb'chr1'\t80\t1\t1\t1\t1\n";
        assertEquals(0,run(file(m),bins,"2\n1\n","decoded"));
        assertEquals(List.of("chr1\t0\t10\topen","chr1\t10\t20\tnuc","chr1\t70\t80\topen"),Files.readAllLines(root.resolve("decoded/states.bed")));
        assertTrue(Files.readString(root.resolve("decoded/posteriors.tsv")).contains("chr1\t70\t80\t1.000000\t0.000000\t0.000000"));
    }

    @Test void originalDecodingBatchesCanRevisitChromosomes() throws Exception {
        String bins="chrXII\t10\t1\t2\t3\t4\nchrI\t10\t1\t2\t3\t4\nchrXII\t100\t1\t2\t3\t4\n";
        var m=model("poisson");
        m.put("startprob",new double[]{0,0,1});
        assertEquals(0,run(file(m),bins,"1\n1\n1\n","revisit"));
        assertEquals(List.of("chrXII\t0\t10\topen","chrI\t0\t10\topen","chrXII\t90\t100\topen"),
                Files.readAllLines(root.resolve("revisit/states.bed")));
        Path fold=root.resolve("fold.bdg");
        Files.writeString(fold,"chrI\t0\t20\t1\nchrXII\t0\t100\t1\n");
        var rows=List.of(new Macs3HmmratacPeaks.Segment("chrXII",0,10,"open"),
                new Macs3HmmratacPeaks.Segment("chrI",0,10,"open"),
                new Macs3HmmratacPeaks.Segment("chrXII",0,90,"bg"),
                new Macs3HmmratacPeaks.Segment("chrXII",90,100,"open"));
        assertEquals(0,Macs3HmmratacPeaks.write(rows,fold,100,root.resolve("revisit.narrowPeak")));
    }

    @Test void invalidModelAndMismatchedLengthsWithholdResults() throws Exception {
        var m=model("gaussian");m.put("i_background_region",2);
        String bin="chr1\t10\t1\t2\t3\t4\n";
        assertEquals(2,run(file(m),bin,"1\n","bad-model"));
        assertFalse(Files.exists(root.resolve("bad-model/posteriors.tsv")));
        assertEquals(2,run(file(model("poisson")),bin,"2\n","bad-length"));
        assertFalse(Files.exists(root.resolve("bad-length/states.bed")));
        assertEquals(2,run(file(model("poisson")),bin.replace("1\t2","1.5\t2"),"1\n","bad-count"));
    }

    @Test void impossibleEmissionFailsAndMissingModelSkips() throws Exception {
        var m=model("poisson");m.put("lambdas",new double[3][4]);
        String bin="chr1\t10\t0\t2\t0\t0\n";
        assertEquals(2,run(file(m),bin,"1\n","impossible"));
        assertTrue(Files.readString(root.resolve("impossible/WARNINGS.md")).contains("No finite HMM"));
        assertEquals(3,run(root.resolve("absent.json"),bin,"1\n","missing"));
        assertTrue(Files.readString(root.resolve("missing/WARNINGS.md")).contains("Restore"));
    }
}
