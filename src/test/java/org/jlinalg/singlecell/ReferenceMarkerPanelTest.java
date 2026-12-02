/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;
import java.io.IOException;
import java.io.StringReader;
import java.util.Set;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class ReferenceMarkerPanelTest {
    private static final String FIRST="human_liver\tcelltype.l2\tcelltype.l2\tVascual source label\t\t\t\t1\tEGRI1\n";
    private static final String SECOND="human_liver\tcelltype.l2\tcelltype.l2\tVascual source label\t\t\t\t2\tIL7R\n";
    private static final String OTHER="human_liver\tcelltype.l2\tcelltype.l2\tOther\t\t\t\t1\tEGRI1\n";
    private static ReferenceMarkerPanel read(String rows)throws IOException {
        return ReferenceMarkerPanel.read(new StringReader(ReferenceMarkerPanel.HEADER+'\n'+rows));
    }
    @Test void literalSpellingNonmatchesAndRepeatedSourceGenesRemainVisible()throws Exception {
        var panel=read(FIRST+SECOND+OTHER);var rows=panel.membership(Set.of("EGRI1","il7r"),"human_liver","celltype.l2");
        assertEquals(3,rows.size());assertTrue(rows.get(0).present());assertFalse(rows.get(1).present());assertTrue(rows.get(2).present());
        assertEquals("Vascual source label",rows.get(0).marker().sourceLabel());assertEquals("EGRI1",rows.get(0).marker().gene());
        assertEquals(3,panel.membership(Set.of(),"human_liver","celltype.l2").size());
        assertThrows(IllegalArgumentException.class,()->panel.membership(Set.of("EGRI1"),"human_liver","absent"));
    }
    @Test void incompleteRanksReappearingClassesAndBrokenFieldsAreRefused() {
        assertThrows(IOException.class,()->read(SECOND));
        assertThrows(IOException.class,()->read(FIRST+FIRST));
        assertThrows(IOException.class,()->read(FIRST+OTHER+SECOND));
        assertThrows(IOException.class,()->read(FIRST.replace("EGRI1","EGRI1\textra")));
        assertThrows(IOException.class,()->read(""));
    }
}
