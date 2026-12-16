/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class XenaCliTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    private final PrintStream log = new PrintStream(bytes);
    private Path file(String name,String value) throws IOException {return Files.writeString(temp.resolve(name),value);}
    private int fetch(String name,String... flags) throws IOException {
        var args = new ArrayList<>(List.of("fetch-original","--expression-dataset","dataset",
                "--hub","https://tcga.xenahubs.net","--genes",file("genes","TP53\n").toString(),"--out",temp.resolve(name).toString()));
        args.addAll(List.of(flags));return XenaCli.run(args.toArray(String[]::new),log,log);
    }
    @Test void familyHelpIncludesAllScientificRoutes() {
        assertEquals(0,XenaCli.run(new String[]{"--help"},log,log));
        for(String op:List.of("fetch-original","compare","fetch")) assertTrue(bytes.toString().contains(op));
        assertEquals(2,XenaCli.run(new String[]{"bad"},log,log));
    }
    @Test void sourceIdentifiersAreOrderedAndNeverCollapsed() throws Exception {
        assertEquals(List.of("TCGA-X-01","TCGA-X-11","Ensembl.7"),XenaCli.identifiers(file("s","TCGA-X-01\nTCGA-X-11\nEnsembl.7\n")));
        for (String s:List.of("A\nA\n","A\tB\n","A\"B\n","A\\B\n","\n")) assertThrows(IOException.class,()->XenaCli.identifiers(file("bad",s)));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->XenaCli.identifiers(file("empty","")));
    }
    @Test void pairClinicalOptionsAndRejectUnknownSpelling() throws Exception {
        assertEquals(2,fetch("a","--phenotype-dataset","clinical"));
        assertEquals(2,fetch("b","--fields",file("fields","gender\n").toString()));
        assertEquals(2,fetch("c","--made-up","x"));
    }
    @Test void missingPythonAndArchivedResponseAreActionable() throws Exception {
        assertEquals(3,fetch("noPython","--python",temp.resolve("missing").toString()));
        assertTrue(Files.readString(temp.resolve("noPython/WARNINGS.md")).contains("--python"));
        assertEquals(3,fetch("noCache","--replay",temp.resolve("missing").toString()));
        assertEquals(3,fetch("noLib","--python-library",temp.resolve("missing").toString()));
    }
}
