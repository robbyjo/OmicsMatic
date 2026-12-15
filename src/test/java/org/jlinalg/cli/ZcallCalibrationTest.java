/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.ZcallCalibrationModel.*;
import static org.jlinalg.cli.ZcallCalibrationInput.*;
import java.io.IOException;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ZcallCalibrationTest {
    @TempDir Path dir;

    @Test void distinctOriginalDenominatorsGateTrainingAndEvaluation() {
        var site=new Site("locus",72,new Homo(12,1,.1,.1,.02),new Homo(16,.05,1,.01,.1));
        assertTrue(common(site,101,true));
        assertFalse(common(site,101,false));
        assertFalse(common(site,102,true));
        assertFalse(common(new Site("sparse",80,site.aa(),new Homo(9,.05,1,.01,.1)),101,false));
    }

    @Test void predictsTheMinorClusterFromTheCommonClusterAndKeepsTiesAsAA() {
        Fit[] fits={new Fit(.2,.5,0,0),new Fit(.1,.25,0,0),new Fit(.01,2,0,0),new Fit(.03,3,0,0)};
        Homo aa=new Homo(10,.2,.1,.2,.02),bb=new Homo(10,.1,.9,.01,.1);
        var lim=threshold(new Site("tie",2,aa,bb),fits,7,.2);
        assertEquals(.755,lim.tx(),1e-13);
        assertEquals(.24,lim.ty(),1e-13);
        var flip=threshold(new Site("B",0,new Homo(0,0,0,0,0),bb),fits,7,.2);
        assertEquals(.17,flip.tx(),1e-13);
        assertEquals(.46,flip.ty(),1e-13);
        assertNull(threshold(new Site("low",0,aa,bb),fits,7,.2001));
        assertNull(threshold(new Site("small",9,new Homo(2,1,.1,0,0),new Homo(2,.1,1,0,0)),fits,7,.2));
    }

    @Test void detectsReversedAxesAndUsesTheSpecialSdRegressionWeight() {
        Site reversed=new Site("rev",20,new Homo(18,.2,1,.01,.4),new Homo(12,.85,.15,.2,.04));
        var t=Training.of(reversed);
        assertEquals(.2,t.x()); assertEquals(.15,t.y());
        assertEquals(.01,t.sx()); assertEquals(.04,t.sy());
        assertEquals(12,t.weight(2,true));
        assertEquals(1/Math.sqrt(1.0/12+1.0/18),t.weight(3,true));
        assertEquals(1,t.weight(2,false));
        assertThrows(IOException.class,()->models(List.of(t,t,t),true));
    }

    @Test void propagatesIndependentPolarVariancesThroughTheEgtJacobian() {
        var h=polar(10,2,.5,.2,.1);
        assertEquals(1,h.x(),1e-15); assertEquals(1,h.y(),1e-15);
        double sd=Math.sqrt(Math.pow(Math.PI*.1/2,2)+.01);
        assertEquals(sd,h.sx(),1e-15); assertEquals(sd,h.sy(),1e-15);
    }

    @Test void checksInputChoiceAndMissingCalibrationFiles() {
        var log=new ArrayList<String>();
        var meta=new HashMap<String,Object>();
        assertThrows(IOException.class,()->ZcallCalibration.run(Map.of("report","a","clusters","b"),dir,meta,log));
        assertThrows(IOException.class,()->ZcallCalibration.run(Map.of("clusters","a","z-grid","3,7"),dir,meta,log));
        assertThrows(NoSuchFileException.class,()->ZcallCalibration.run(Map.of("report",dir.resolve("absent").toString()),dir,meta,log));
    }
}
