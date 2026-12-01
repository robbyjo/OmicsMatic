package org.jlinalg.singlecell;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScranHvgSelection.*;

/** Complete selections produced by unmodified getTopHVGs from all three releases. */
class ScranHvgOriginalTest {
    @Test void everyOriginalFullTableSelectionAndNameIsCompared() throws Exception {
        byte[] raw;
        try (var stream=getClass().getResourceAsStream("/org/jlinalg/singlecell/scran/hvg-original.bin")) {
            assertNotNull(stream); raw=stream.readAllBytes();
        }
        var b=ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        byte[] magic=new byte[8]; b.get(magic);
        assertEquals("SCRANHVG",new String(magic,StandardCharsets.US_ASCII));
        assertEquals(1,b.getInt());
        int cases=b.getInt(); assertEquals(2112,cases);
        long allRows=0, selectedRows=0;
        for (int example=0; example<cases; example++) {
            int rows=b.getInt(), hasCount=b.getInt(), count=b.getInt();
            Double prop=nullable(b.getDouble()), varianceThreshold=nullable(b.getDouble()), fdrThreshold=nullable(b.getDouble());
            double[] variation=new double[rows], fdr=new double[rows];
            String[] names=new String[rows];
            for (int i=0;i<rows;i++) variation[i]=b.getDouble();
            for (int i=0;i<rows;i++) {fdr[i]=b.getDouble();names[i]="gene."+(i+1);}
            int expectedCount=b.getInt();
            int[] expected=new int[expectedCount];
            String[] expectedNames=new String[expectedCount];
            for (int i=0;i<expectedCount;i++) {expected[i]=b.getInt()-1;expectedNames[i]=names[expected[i]];}
            var options=new Options(hasCount==1?count:null,prop,varianceThreshold,fdrThreshold);
            assertArrayEquals(expected,indices(variation,fdr,options),"complete original selection "+example);
            assertArrayEquals(expectedNames,names(names,variation,fdr,options),"original names "+example);
            allRows+=rows;selectedRows+=expectedCount;
        }
        assertFalse(b.hasRemaining());
        assertTrue(allRows>150000); assertTrue(selectedRows>5000);
        System.out.println("SCRAN_ORIGINAL_HVG_CASES "+cases+" FULL_INPUT_ROWS "+allRows+" SELECTED_ROWS "+selectedRows);
    }

    private static Double nullable(double value) { return Double.isNaN(value)?null:value; }
}
