/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.LineModels.*;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;

class LineModelsTest {
    private final List<String> warnings=new ArrayList<>();
    private final List<Model> models=List.of(new Model("same",.2,1,.95,.2),
            new Model("opposite",.1,-1,.98,.3),new Model("shallow",.15,.25,.90,.5));

    private List<Observation> sample() {
        var rows=new ArrayList<Observation>();
        for (int i=1;i<=24;i++) {
            double slope=switch (i%3) { case 1 -> 1; case 2 -> -1; default -> .35; };
            rows.add(new Observation("row"+i,i/100.,.01+i/5000.,i/100.*slope+.005*(i%4-1),.015-i/6000.));
        }
        return rows;
    }

    @Test void orientationAndLargestMarginalVariance() {
        var v=shape(2,.999);
        assertEquals(1,v.yy());
        assertEquals(2.003/7.997,v.xx(),1e-14);
        assertEquals(3.996/7.997,v.xy(),1e-14);
        assertEquals(-v.xy(),shape(-2,.999).xy());
        assertEquals(v.xx(),shape(.5,.999).yy(),1e-14);
        assertEquals(new Shape(1,0,1),shape(0,0));
        assertEquals(new Shape(0,0,1),shape(Double.POSITIVE_INFINITY,1));
    }

    @Test void nullScaleAndZeroPriorRemainValidForFixedModels() throws IOException {
        var m=List.of(new Model("null",0,1,.9,4),new Model("absent",1,2,.9,0));
        var r=fit(sample(),m,"fixed",false,0,100,warnings);
        for (var p:r.posterior()) assertArrayEquals(new double[]{1,0},p);
        assertThrows(IOException.class,()->fit(sample(),m,"shared",false,0,100,warnings));
    }

    // Reference values from Pirinen linemodels 0.4.0 with r.lkhood=.15,
    // par.include=list(scales=rep(TRUE,3)), shared then separate scale fits.
    @Test void fixedClassificationMatchesR() throws IOException {
        var r=fit(sample(),models,"fixed",false,.15,100,warnings);
        assertArrayEquals(new double[]{.0849243213326118,.4593089457405075,.4557667329268808},
                r.posterior()[0],1e-13);
        assertArrayEquals(r.fitted()[0],r.posterior()[0]);
    }

    @Test void twoStageRestoresPriorsForReporting() throws IOException {
        var r=fit(sample(),models,"two-stage",false,.15,100,warnings);
        var first=r.steps().get(1);
        assertEquals(.1177201185354278,first.scales()[0],1e-7);
        assertEquals(first.scales()[0],first.scales()[2]);
        assertEquals(47.63464595959498,first.likelihood(),1e-6);
        var last=r.steps().get(2);
        assertArrayEquals(new double[]{.1087191778846226,.1168816347364321,.1275581110080899},last.scales(),1e-7);
        assertArrayEquals(new double[]{.3552265405860578,.3232752508463206,.3214982085676216},last.weights(),1e-7);
        assertEquals(47.77567395176864,last.likelihood(),1e-6);
        assertEquals(.2125011051824928,r.posterior()[0][0],1e-7);
        assertEquals(.3720957263752843,r.fitted()[0][0],1e-7);
        assertEquals(.2,r.priors()[0]);
        assertTrue(warnings.isEmpty());
    }

    @Test void enforcesIterationLimit() {
        var e=assertThrows(IOException.class,()->fit(sample(),models,"two-stage",false,.15,1,warnings));
        assertTrue(e.getMessage().contains("did not converge"));
    }

    @Test void heldOutTraitsAreScoredWithoutChangingModel() throws IOException {
        var base=sample();
        var full=sample();
        full.add(new Observation("FinnGen:extra",.82,.01,.79,.01));
        assertEquals(studyModels(base,false,true),studyModels(full,true,true));
        assertNotEquals(studyModels(base,false,true),studyModels(full,false,true));
        var a=fit(base,models,"separate",false,.15,100,warnings);
        var b=fit(full,models,"separate",true,.15,100,warnings);
        assertArrayEquals(a.steps().get(1).scales(),b.steps().get(1).scales());
        assertEquals(25,b.posterior().length);
        assertEquals(1,Arrays.stream(b.posterior()[24]).sum(),1e-14);
    }

    @Test void studyUsesSampleSdAndStrictThreshold() throws IOException {
        var rows=List.of(new Observation("a",.01,.002,.04,.003),new Observation("b",.02,.002,.08,.004));
        var x=studyModels(rows,false,true);
        var auto=studyModels(rows,false,false);
        for (int i=0;i<3;i++) {
            assertEquals(Math.sqrt(.0008),x.get(i).scale(),1e-12);
            assertEquals(x.get(i).slope()/2,auto.get(i).slope());
        }
        assertEquals("uncategorized",LineModelsCli.group("F-XCI",.8));
        assertEquals("F-XCI",LineModelsCli.group("F-XCI",Math.nextUp(.8)));
    }
}
