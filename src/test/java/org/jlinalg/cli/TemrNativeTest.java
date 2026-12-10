/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TemrNativeTest {
    @TempDir Path dir;
    static final String HEADER="snp\tpopulation\teffect_allele\tother_allele\tbeta_x\tse_x\tbeta_y\tse_y\n";
    static final String[] NAMES={"T1","T2","A"};
    Path fixture(int n,double offset) throws IOException {
        StringBuilder b=new StringBuilder(HEADER);
        for (int i=0;i<n;i++) for (int j=0;j<3;j++) {
            double x=.06+.015*i+.003*j, sx=.008+.001*j,sy=.015+.002*(i%3)+.003*j;
            double y=offset*(j==0?1:0)+x*(.21+.09*j)+.014*Math.sin((i+1)*(j+1));
            b.append(String.join("\t","rs"+i,NAMES[j],"A","G",""+x,""+sx,""+y,""+sy)).append('\n');
        }
        return Files.writeString(dir.resolve("input.tsv"),b);
    }
    Path rho(double a,double b,double c) throws IOException {
        return Files.writeString(dir.resolve("rho.tsv"),"population\tT1\tT2\tA\nT1\t1\t"+a+"\t"+b+
                "\nT2\t"+a+"\t1\t"+c+"\nA\t"+b+"\t"+c+"\t1\n");
    }
    TemrData read(Path f,Path r) throws IOException {return TemrData.read(f,"T1,T2,A",r);}

    @Test void zeroCorrelationGivesTheInverseVarianceRatioMeanAtTheSpecifiedScale() throws Exception {
        var d=read(fixture(12,0),rho(0,0,0));
        for (var mode:TemrModel.Convention.values()) {
            var model=new TemrModel(d,mode,false);
            for (int t=0;t<2;t++) {
                double weighted=0,varianceSum=0;
                for (var variant:d.rows()) {
                    var r=variant[t];double ratio=r.y()/r.x();
                    double v=(r.sy()*r.sy()+ratio*ratio*r.sx()*r.sx())/(r.x()*r.x());
                    double w=1/(mode==TemrModel.Convention.PAPER ? v : v*v);
                    weighted+=ratio*w;varianceSum+=w;
                }
                var f=model.fits[t];
                assertEquals("OK",f.status());
                assertEquals(weighted/varianceSum,f.beta(),1e-12);assertEquals(Math.sqrt(1/varianceSum),f.se(),1e-12);
                assertEquals(f.beta()*f.beta()*varianceSum,f.lr(),1e-9);
            }
        }
    }
    @Test void multivariateConditionalMeanAndVarianceUseAllOtherPopulations() throws Exception {
        double a=.45,b=-.2,c=.3;
        var d=read(fixture(11,0),rho(a,b,c));
        var m=new TemrModel(d,TemrModel.Convention.PAPER,false);
        double h1=(a-b*c)/(1-c*c),h2=(b-a*c)/(1-c*c);
        for (int i=0;i<d.rows().length;i++) {
            var r=m.ratios[i];
            double adjusted=r[0].value()-r[0].scale()*(h1*(r[1].value()-m.populations[1].effect())/r[1].scale()
                    +h2*(r[2].value()-m.populations[2].effect())/r[2].scale());
            assertEquals(adjusted,m.contributions[0][i].adjusted(),1e-12);
            assertEquals(r[0].scale()*Math.sqrt(1-a*h1-b*h2),m.contributions[0][i].sd(),1e-12);
        }
    }
    @Test void paperStandardizesAuxiliaryResidualsBeforeRankTestingWithUnequalWaldScales() throws Exception {
        Path input=fixture(14,0),correlation=rho(.45,-.2,.3);
        var baseline=new TemrModel(read(input,correlation),TemrModel.Convention.PAPER,false);
        var rows=Files.readAllLines(input);
        double factor=1e9;
        for (int i=1;i<rows.size();i++) {
            String[] fields=rows.get(i).split("\t");
            if (fields[1].equals("T2")) {
                fields[6]=Double.toString(Double.parseDouble(fields[6])*factor);
                fields[7]=Double.toString(Double.parseDouble(fields[7])*factor);
                rows.set(i,String.join("\t",fields));
            }
        }
        Files.write(input,rows);
        var data=read(input,correlation);
        var paper=new TemrModel(data,TemrModel.Convention.PAPER,false);
        var release=new TemrModel(data,TemrModel.Convention.PACKAGE,false);
        for (int j=0;j<2;j++) {
            double unit=j==1 ? factor : 1;
            assertEquals("OK",paper.fits[j].status());
            assertEquals(baseline.fits[j].beta(),paper.fits[j].beta()/unit,1e-12);
            assertEquals(baseline.fits[j].se(),paper.fits[j].se()/unit,1e-12);
            assertEquals(baseline.fits[j].lr(),paper.fits[j].lr(),1e-9);
        }
        assertEquals(2,paper.contributions[0][0].rank());
        assertEquals(1,release.contributions[0][0].rank());
    }

    @Test void estimatedPearsonUsesDeclaredDenominator() throws Exception {
        var d=read(fixture(15,0),null);
        double[] values=new double[2];int k=0;
        for (var mode:TemrModel.Convention.values()) {
            var m=new TemrModel(d,mode,false);
            double[] a=new double[15],b=new double[15];
            for (int i=0;i<15;i++) {
                for (int j=0;j<2;j++) {
                    var r=d.rows()[i][j];double ratio=r.y()/r.x(),v=(r.sy()*r.sy()+ratio*ratio*r.sx()*r.sx())/(r.x()*r.x());
                    if (j==0) a[i]=ratio/(mode==TemrModel.Convention.PAPER ? Math.sqrt(v) : v);
                    else b[i]=ratio/(mode==TemrModel.Convention.PAPER ? Math.sqrt(v) : v);
                }
            }
            double ax=Arrays.stream(a).average().orElseThrow(),bx=Arrays.stream(b).average().orElseThrow(),aa=0,ab=0,bb=0;
            for(int i=0;i<15;i++) {double x=a[i]-ax,y=b[i]-bx;aa+=x*x;ab+=x*y;bb+=y*y;}
            values[k++]=m.rho[0][1];assertEquals(ab/Math.sqrt(aa*bb),m.rho[0][1],1e-12);
        }
        assertTrue(Math.abs(values[0]-values[1])>1e-4);
    }
    @Test void significantEggerInterceptSelectsDifferentDocumentedRatios() throws Exception {
        var d=read(fixture(18,.32),rho(.2,-.1,.1));
        var paper=new TemrModel(d,TemrModel.Convention.PAPER,true);
        var release=new TemrModel(d,TemrModel.Convention.PACKAGE,true);
        assertEquals("EGGER",paper.populations[0].selected());
        assertTrue(paper.populations[0].intercept().p()<.05);
        for (int i=0;i<d.rows().length;i++) {
            assertEquals(paper.populations[0].egger().beta(),paper.ratios[i][0].value());
            assertEquals(release.populations[0].intercept().beta(),release.ratios[i][0].value());
        }
        assertTrue(Math.abs(paper.fits[0].beta()-release.fits[0].beta())>.01);
    }
    @Test void twoInstrumentsNeedIndependentCorrelationAndAPrespecifiedNoPleiotropyModel() throws Exception {
        var two=fixture(2,0);
        var d=read(two,rho(0,0,0));
        assertEquals("UNDEFINED_POPULATION_FIT",new TemrModel(d,TemrModel.Convention.PAPER,true).fits[0].status());
        assertEquals("OK",new TemrModel(d,TemrModel.Convention.PAPER,false).fits[0].status());
        var estimated=new TemrModel(read(two,null),TemrModel.Convention.PAPER,false);
        assertNotEquals("OK",estimated.fits[0].status());
    }
    @Test void singularAuxiliariesAndDeterministicTargetsHaveExplicitStatuses() throws Exception {
        var d=read(fixture(10,0),rho(0,0,1));
        var paper=new TemrModel(d,TemrModel.Convention.PAPER,false);
        var release=new TemrModel(d,TemrModel.Convention.PACKAGE,false);
        assertTrue(paper.fits[0].status().contains("SINGULAR_AUXILIARY"));
        assertEquals("OK",release.fits[0].status());assertEquals(1,release.contributions[0][0].rank());
        assertTrue(release.fits[1].status().contains("NONPOSITIVE_CONDITIONAL_VARIANCE"));
    }
    @Test void rejectsAlleleMismatchMissingPairsAndInvalidRho() throws Exception {
        Path f=fixture(5,0);String raw=Files.readString(f);
        Files.writeString(f,raw.replace("rs0\tA\tA\tG","rs0\tA\tG\tA"));
        assertThrows(IOException.class,()->read(f,null));
        Files.writeString(f,raw.substring(0,raw.lastIndexOf("rs4\tA\t")));
        assertThrows(IOException.class,()->read(f,null));
        Files.writeString(f,raw);Path invalid=rho(.9,.9,-.9);
        assertThrows(IOException.class,()->read(f,invalid));
    }
    @Test void roundedCorrelationBoundaryIsDeclaredAndNeverProjected() throws Exception {
        Path f=fixture(9,0),r=rho(.5,.5,-.500000001);
        assertThrows(IOException.class,()->read(f,r));
        var d=TemrData.read(f,"T1,T2,A",r,9);
        assertEquals(-.500000001,d.rho()[1][2]);
        assertTrue(d.minRhoEigenvalue()<0);
        assertTrue(new TemrModel(d,TemrModel.Convention.PAPER,false).fits[0].status().contains("DECLARED_PRECISION"));
        assertThrows(IOException.class,()->TemrData.read(f,"T1,T2,A",r,12));
    }
    @Test void commandWritesDiagnosticsAndRefusesUnknownConvention() throws Exception {
        Path f=fixture(12,0),r=rho(.2,.1,.3),dest=dir.resolve("result");
        String[] args={"fit","--instruments",f.toString(),"--populations","T1,T2,A","--rho",r.toString(),"--convention","paper","--out",dest.toString()};
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(0,TemrCli.run(args,sink,sink));
            assertEquals(3,Files.readAllLines(dest.resolve("temr.tsv")).size());
            assertEquals(37,Files.readAllLines(dest.resolve("ratios.tsv")).size());
            assertEquals(10,Files.readAllLines(dest.resolve("correlations.tsv")).size());
            args[8]="wrong";args[10]=dir.resolve("invalid").toString();assertEquals(2,TemrCli.run(args,sink,sink));
        }
    }
}
