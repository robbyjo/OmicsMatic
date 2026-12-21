/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LavaPartitionStudyTest {
    @TempDir Path tmp;

    private LavaPartition.Result region(int start, int count, boolean x) {
        var cuts = new ArrayList<LavaPartition.Cut>();
        for (int i=1; i<count; i++)
            cuts.add(new LavaPartition.Cut(i,.02,.01,i*3000,i*6000,start+i*100,0,0));
        return new LavaPartition.Result(x ? "X" : "XY",x ? 263 : 489,x ? 263 : 0,0,
                start,start+count*100,6000*count,3000*count,cuts,new double[0]);
    }

    private Path fixture(boolean badX, boolean badPAR2) throws IOException {
        var b = new StringBuilder("LOC\tCHR\tSTART\tSTOP\n");
        for (int i=1; i<=2495; i++)
            b.append(i).append('\t').append(Math.min(i,22)).append('\t').append(i*10).append('\t').append(i*10+9).append('\n');
        int id = 2495;
        for (int p : new int[]{1000,3000}) {
            for (int j=0; j<(p==1000 ? 4 : 71); j++) {
                int pos = p+100*j;
                b.append(++id).append("\t23\t").append(pos).append('\t')
                        .append(pos+99-(badX && id==2502 ? 1 : 0)).append('\n');
            }
        }
        b.append("2571\t23\t").append(badPAR2 ? 154933612 : 154931044).append("\t155260560\n");
        return Files.writeString(tmp.resolve("loci.tsv"),b);
    }

    private List<String> report(Path loci, String mask) throws IOException {
        var o = new HashMap<String,String>();
        o.put("loci",loci.toString());
        if (mask!=null) o.put("exclude",Files.writeString(tmp.resolve("exclude.tsv"),mask).toString());
        var notes = new ArrayList<String>();
        LavaPartitionStudy.report(o,tmp,new HashMap<>(),notes,region(3000,71,true),region(1000,4,false),
                region(154933612,1,false));
        assertEquals(2,notes.size());
        return Files.readAllLines(tmp.resolve("influence.tsv"));
    }

    @Test void preservesSuppliedBoundaryAndSeparateDenominators() throws Exception {
        var rows = report(fixture(false,false),"LOC\n1\n3\n");
        assertEquals(4,rows.size());
        double phi = 76.0/2495;
        assertEquals(phi,Double.parseDouble(rows.get(1).split("\t")[3]));
        assertEquals(76.0/2479,Double.parseDouble(rows.get(2).split("\t")[3]));
        assertEquals(76.0/2493,Double.parseDouble(rows.get(3).split("\t")[3]));
        assertArrayEquals(new double[]{2*phi,phi,1.5*phi,phi/2,phi/4,3*phi/8},
                Arrays.stream(rows.get(1).split("\t")).skip(4).mapToDouble(Double::parseDouble).toArray(),1e-14);
        var combined = Files.readAllLines(tmp.resolve("verified-X.tsv"));
        assertEquals(77,combined.size());
        assertEquals("2571\t23\t154931044\t155260560\tsupplied_PAR2",combined.get(76));
    }

    @Test void rejectsAlteredInferredAndSuppliedCoordinates() {
        assertThrows(IOException.class,() -> report(fixture(true,false),null));
        assertThrows(IOException.class,() -> report(fixture(false,true),null));
    }

    @Test void checksAutosomeMaskMembershipAndUniqueness() throws Exception {
        var f = fixture(false,false);
        for (String excluded : List.of("LOC\n2496\n","LOC\n42\n42\n","LOC\n","CHR\n1\n"))
            assertThrows(IOException.class,() -> report(f,excluded));
    }

    @Test void usesTheFullSampleCenterForPartiallyMissingMarkers() {
        float[] z = new float[4];
        // 00, 01 (missing), 10, 11 for one allele-2 dosage of each kind.
        assertTrue(LavaPartition.normalize(new byte[]{(byte)0xe4},z,.01f));
        float sd = (float)Math.sqrt((5f+.75f*.75f-.75f*3)/3f);
        assertArrayEquals(new float[]{-.75f/sd,0,.25f/sd,1.25f/sd},z,1e-7f);
        assertFalse(LavaPartition.normalize(new byte[]{0x55},z,.01f));
        assertFalse(LavaPartition.normalize(new byte[]{(byte)0xaa},z,.01f));
    }
}
