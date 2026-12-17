/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class FishQuantCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private final FishQuantCli.Width defaultWidth=new FishQuantCli.Width(.4,1.0,2.8);
    int call(String... args) {
        var s=new PrintStream(messages);
        return FishQuantCli.run(args,s,s);
    }
    @Test void help() {assertEquals(0,call("--help"));}
    @Test void badAction() {assertEquals(2,call("detect"));}
    @Test void unknownOption() {assertEquals(2,call("fit","--radius","3"));}
    @Test void missingInput() {
        assertEquals(3,call("fit","--stack",dir.resolve("missing.tif").toString(),"--out",dir.resolve("out").toString()));
        assertTrue(messages.toString().contains("SKIP3"));
    }
    @Test void nonImage() throws IOException {
        var file=Files.writeString(dir.resolve("x.tif"),"invalid");
        assertThrows(IOException.class,()->FishQuantCli.read(file));
    }
    @Test void widthUnits() throws IOException {
        assertEquals(new FishQuantCli.Width(.5,1,2),FishQuantCli.width("50,100,200","xy",100));
    }
    @Test void range() {
        for (String bad:new String[]{"1,2","1,0,3","3,4,2","4,4,4","0,1,3","1,2,NaN","1,2,Infinity"})
            assertThrows(IOException.class,()->FishQuantCli.width(bad,"z",100));
    }
    @Test void integratedPeak() {
        var h=FishQuantCli.integral(0,1);
        assertEquals(.9598504379197684,h.value(),1e-13);
        assertEquals(0,h.dCenter(),1e-14);
    }
    @Test void symmetry() {
        var a=FishQuantCli.integral(.7,1.1);
        var b=FishQuantCli.integral(-.7,1.1);
        assertEquals(a.value(),b.value(),1e-14);
        assertEquals(-a.dCenter(),b.dCenter(),1e-14);
        assertEquals(a.dWidth(),b.dWidth(),1e-14);
    }
    @Test void finiteDifference() {
        double ds=1e-5;
        for(double x:new double[]{-1,.15,2.6}) {
            var g=FishQuantCli.integral(x,1.25);
            assertEquals((FishQuantCli.integral(x-ds,1.25).value()-FishQuantCli.integral(x+ds,1.25).value())/(2*ds),
                    g.dCenter(),1e-9);
            assertEquals((FishQuantCli.integral(x,1.25+ds).value()-FishQuantCli.integral(x,1.25-ds).value())/(2*ds),
                    g.dWidth(),1e-9);
        }
    }

    static FishQuantCli.Crop crop(double background) {
        double[] pixels=new double[9*9*7];
        int i=0;
        for(int z=0;z<7;z++) for(int y=0;y<9;y++) for(int x=0;x<9;x++)
            pixels[i++]=background+480*FishQuantCli.integral(x-4.25,1.52).value()
                    *FishQuantCli.integral(y-3.8,1.52).value()*FishQuantCli.integral(z-2.6,1.2).value();
        return new FishQuantCli.Crop(9,9,7,pixels);
    }
    @Test void fitNoiseFree() throws Exception {
        var f=FishQuantCli.fit(crop(12),defaultWidth,defaultWidth);
        assertArrayEquals(new double[]{1.52,1.2,4.25,3.8,2.6,480,12},f.p(),1e-6);
        assertFalse(f.atBound());
        assertTrue(f.rss()<1e-12);
    }
    @Test void detectBound() throws Exception {
        var f=FishQuantCli.fit(crop(8),new FishQuantCli.Width(.5,1.1,1.45),defaultWidth);
        assertEquals(1.45,f.p()[0],1e-9);
        assertTrue(f.atBound());
    }
    @Test void flatCrop() {
        assertThrows(IOException.class,()->FishQuantCli.fit(
                new FishQuantCli.Crop(3,3,3,new double[27]),defaultWidth,defaultWidth));
    }
    @Test void normalEquationsAtTruth() {
        var s=FishQuantCli.evaluate(crop(12),new double[]{1.52,1.2,4.25,3.8,2.6,480,12});
        assertEquals(0,s.rss(),1e-20);
        for (double g:s.g()) assertEquals(0,g,1e-7);
    }
}
