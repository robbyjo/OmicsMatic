/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class UkbnmrOriginalTest {
    @TempDir Path tmp;
    private void write(String file, String data) throws IOException { Files.writeString(tmp.resolve(file), data); }
    private static final List<String> TABLES = List.of("biomarkers", "log_offset");

    @Test void readsReturnedAxesIncludingQuotedIdsAndEmptyDiagnostics() throws IOException {
        write("tables.tsv","table\trows\tcolumns\nbiomarkers\t2\t3\nlog_offset\t0\t2\n");
        write("biomarkers.tsv","eid\tvisit_index\tVal\n\"sample\tone\"\t0\t3.0\n2\t1\tNA\n");
        write("log_offset.tsv","Biomarker\tMinimum\n");
        UkbnmrOriginal.validateTables(tmp, TABLES);
    }

    @Test void incompleteRecordsOrSwappedAxesCannotPass() throws IOException {
        write("tables.tsv","table\trows\tcolumns\nbiomarkers\t1\t3\n");
        write("biomarkers.tsv","eid\tvisit_index\tVal\n1\t0\n");
        assertThrows(IOException.class, () -> UkbnmrOriginal.validateTables(tmp, List.of("biomarkers")));
        write("biomarkers.tsv","visit_index\teid\tVal\n0\t1\t2\n");
        assertThrows(IOException.class, () -> UkbnmrOriginal.validateTables(tmp, List.of("biomarkers")));
    }

    @Test void missingTablesAndDuplicateManifestEntriesCannotPass() throws IOException {
        write("tables.tsv","table\trows\tcolumns\nbiomarkers\t1\t3\n");
        write("biomarkers.tsv","eid\tvisit_index\tVal\n1\t0\t2\n");
        assertThrows(IOException.class, () -> UkbnmrOriginal.validateTables(tmp,TABLES));
        write("tables.tsv","table\trows\tcolumns\nbiomarkers\t1\t3\nbiomarkers\t1\t3\n");
        assertThrows(IOException.class, () -> UkbnmrOriginal.validateTables(tmp,TABLES));
    }

    @Test void missingInputOrRLibraryHasActionableSkip() throws IOException {
        var args = new HashMap<String,String>();
        args.put("input", tmp.resolve("input.tsv").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class, () ->
                UkbnmrOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
        write("input.tsv","eid\t23474-0.0\n0001\t0.45\n");
        args.put("r-library", tmp.resolve("absent").toString());
        var ex = assertThrows(VariantScoreAnalysis.Unavailable.class, () ->
                UkbnmrOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
        assertTrue(ex.getMessage().contains("--r-library"));
    }

    @Test void algorithmAndFlagValidationPrecedeLaunch() throws IOException {
        write("in.tsv","eid\tfield\n1\t2\n");
        var args = new HashMap<String,String>(Map.of("input",tmp.resolve("in.tsv").toString(),"algorithm","3"));
        assertThrows(IllegalArgumentException.class,() -> UkbnmrOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
        args.put("algorithm","2");
        args.put("remove-outlier-plates","sometimes");
        assertThrows(IllegalArgumentException.class,() -> UkbnmrOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
    }
}
