/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class ColocOaPlasmaTest {
    private static List<String> row() {
        List<String> fields=new ArrayList<>(Collections.nCopies(21,"1"));
        fields.set(0,"");
        fields.set(1,"20");
        fields.set(8,"< 1E-1000");
        fields.set(20,"Signal.20.1_KNEE_12:111_G_A");
        return fields;
    }

    @Test void fillOnlyPhenotypeAndKeepOriginalTokens() throws Exception {
        var src=row();
        src.add("");
        var values=ColocOaPlasma.decode(6,src,"KNEE");
        assertEquals("KNEE",values.get(0));
        assertEquals("",src.get(0));
        assertEquals("< 1E-1000",values.get(8));
        assertEquals(21,values.size());
        src.set(0,"KNEE");
        assertEquals(values,ColocOaPlasma.decode(6,src,"HIP"));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "ALLOA","HIPKNEE"})
    void missingOrContradictoryGroup(String previous) {
        assertThrows(IOException.class,()->ColocOaPlasma.decode(6,row(),previous));
    }

    @ParameterizedTest
    @ValueSource(ints={1,2,8,9,10,17,18,19,20})
    void preserveMissingAsFailure(int i) {
        var data=row();
        data.set(i,"");
        assertThrows(IOException.class,()->ColocOaPlasma.decode(6,data,"KNEE"));
    }

    @Test void locusAndWidthAreChecked() {
        var data=row();
        data.set(1,"2");
        assertThrows(IOException.class,()->ColocOaPlasma.decode(6,data,"KNEE"));
        assertThrows(IOException.class,()->ColocOaPlasma.decode(6,row().subList(0,20),"KNEE"));
        var extra=row();
        extra.add("extra");
        assertThrows(IOException.class,()->ColocOaPlasma.decode(6,extra,"KNEE"));
    }
}
