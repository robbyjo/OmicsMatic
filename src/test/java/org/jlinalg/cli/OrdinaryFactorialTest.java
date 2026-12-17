/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OrdinaryFactorialTest {
    private List<OrdinaryFactorial.Row> data(double offset) {
        var rows=new ArrayList<OrdinaryFactorial.Row>();
        for (int i=0;i<2;i++) for (int j=0;j<2;j++) for (int sign:new int[]{-1,1})
            rows.add(new OrdinaryFactorial.Row("a"+i,"b"+j,offset+2*i+4*j+2*i*j+sign));
        return rows;
    }

    @Test void balancedOrthogonalTestsAgreeAcrossDefinitions() throws Exception {
        for (String type:List.of("I","II","III")) {
            var result=OrdinaryFactorial.fit(data(1e12),type,"cells",false);
            assertEquals(4,result.cells().size());
            assertEquals(4,result.errorDf());
            var terms=result.effects();
            assertEquals(18,terms.get(0).ss(),1e-10);
            assertEquals(50,terms.get(1).ss(),1e-10);
            assertEquals(2,terms.get(2).ss(),1e-10);
            assertEquals(8,terms.get(2).errorSS(),1e-10);
            assertEquals(1,terms.get(2).f(),1e-10);
        }
    }

    @Test void additivePoolsInteraction() throws Exception {
        var result=OrdinaryFactorial.fit(data(0),"III","B",true);
        assertEquals(5,result.errorDf());
        assertEquals(2,result.effects().size());
        assertEquals(10,result.effects().get(0).errorSS(),1e-12);
        var means=result.families().get(0).means();
        assertEquals(1,means.get(0).estimate());
        assertEquals(6,means.get(1).estimate());
        assertEquals(.5,means.get(1).variance(),1e-12);
    }

    @Test void unequalCellsUseEqualWeightsAndPooledError() throws Exception {
        var rows=data(0);
        rows.add(new OrdinaryFactorial.Row("a0","b0",0));
        var fit=OrdinaryFactorial.fit(rows,"III","A",false);
        assertEquals(1.6,fit.effects().get(1).errorSS()/5,1e-12);
        var means=fit.families().get(0).means();
        assertEquals(2,means.get(0).estimate());
        assertEquals(5,means.get(1).estimate());
        assertEquals((1.0/3+.5)*1.6/4,means.get(0).variance(),1e-12);
        assertEquals(9*4/(1.0/3+1.5),fit.effects().get(0).ss(),1e-12);
        assertThrows(IOException.class,()->OrdinaryFactorial.fit(rows,"I","B",true));
    }

    @Test void simpleFamiliesAndStructuralZeros() throws Exception {
        var fit=OrdinaryFactorial.fit(data(0),"II","A-within-B",false);
        assertEquals(2,fit.families().size());
        assertEquals("C3",fit.families().get(0).means().get(1).level());
        assertThrows(IOException.class,()->OrdinaryFactorial.fit(data(0).subList(0,6),"III","none",false));
        assertThrows(IOException.class,()->OrdinaryFactorial.fit(data(0),"IV","none",false));
        assertThrows(IOException.class,()->OrdinaryFactorial.fit(data(0),"II","cells",true));
    }
}
