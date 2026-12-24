/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.Locale;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class VinaResultsTest {
    @TempDir Path dir;
    private final String atom = "ATOM      1  C   UNL     1    " +
            String.format(Locale.ROOT,"%8.3f%8.3f%8.3f",1.0,2.0,3.0) + "  1.00  0.00    -0.234 C";
    private String pose(int n, String numbers) {
        return "MODEL "+n+"\nREMARK VINA RESULT:   "+numbers+
                "\nROOT\n"+atom.replace("1.000","4.000")+"\nENDROOT\nENDMDL\n";
    }

    @BeforeEach void mock() throws IOException {
        Files.writeString(dir.resolve(VinaCli.LIGAND),"ROOT\n"+atom+"\nENDROOT\n");
        Files.writeString(dir.resolve("vina.log"),"""
                Using random seed: 39695235
                Refining results ... done.
                -----+------------+----------+----------
                   1  -4.0   0.000  0.000
                   2  -4.0   1.100  2.200
                Writing output ... done.
                """);
        Files.writeString(dir.resolve("poses.pdbqt"),pose(1,"-4.0 0.000 0.000")+pose(2,"-4.0 1.100 2.200"));
    }

    @Test void preservesTiesAndCoordinatesCanChange() throws IOException {
        assertEquals(2,VinaResults.write(dir));
        var lines=Files.readAllLines(dir.resolve("poses.tsv"));
        assertEquals(3,lines.size());
        assertEquals("2\t-4.0\t1.100\t2.200",lines.get(2));
    }

    private void replace(String file, String a, String b) throws IOException {
        Path f=dir.resolve(file);
        String before=Files.readString(f);
        assertTrue(before.contains(a));
        Files.writeString(f,before.replace(a,b));
    }

    private void fails() {
        assertThrows(IOException.class,()->VinaResults.write(dir));
        assertFalse(Files.exists(dir.resolve("poses.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"MODEL 2","ENDMDL","REMARK VINA RESULT:","ROOT","ATOM      1",
            "-0.234","1.100","4.000","-4.0"})
    void detectsChangedModels(String s) throws IOException {
        replace("poses.pdbqt",s,"X".repeat(s.length()));
        fails();
    }

    @ParameterizedTest @ValueSource(strings={"Writing output ... done.","39695235","Refining results ... done.",
            "-----+------------+----------+----------","2.200","2  -4.0"})
    void detectsLogChanges(String s) throws IOException {
        replace("vina.log",s,"");
        fails();
    }

    @ParameterizedTest @ValueSource(strings={"-4.1   1.100  2.200","-3.9   -0.01  2.200",
            "-3.9   3.000  2.200","-3.9   NaN  2.200"})
    void rejectsConsistentButImpossibleRows(String numbers) throws IOException {
        replace("vina.log","-4.0   1.100  2.200",numbers);
        replace("poses.pdbqt","-4.0 1.100 2.200",numbers);
        fails();
    }

    @Test void rejectsAnExtraModel() throws IOException {
        Files.writeString(dir.resolve("poses.pdbqt"),pose(3,"-3.0 1.000 1.000"),StandardOpenOption.APPEND);
        fails();
    }

    @Test void rejectsMissingLog() throws IOException {
        Files.delete(dir.resolve("vina.log"));
        fails();
    }
}
