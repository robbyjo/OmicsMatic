/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class AnnoyCliTest {
    @TempDir Path temp;

    static final String REF = "cell\ta\tb\n007\t1\t2\nNA\t3\t2\n";
    static final String QUERY = "cell\ta\tb\nISS\t0\t-1.5\n";
    static final String COUNTS = "cell\tc\nNA\t1\n007\t2\n";

    private void invalid(int expected, String message, String ref, String query, String counts,
                         String... options) throws IOException {
        Path out = temp.resolve("out");
        var args = new ArrayList<>(List.of(counts==null ? "neighbors" : "impute",
                "--reference",Files.writeString(temp.resolve("ref"),ref).toString(),
                "--query",Files.writeString(temp.resolve("query"),query).toString(),
                "--python",temp.resolve("missing-python").toString(),"--out",out.toString()));
        if (counts!=null) {
            args.add("--counts");
            args.add(Files.writeString(temp.resolve("raw"),counts).toString());
        }
        args.addAll(Arrays.asList(options));
        var err = new ByteArrayOutputStream();
        assertEquals(expected,AnnoyCli.run(args.toArray(String[]::new),System.out,new PrintStream(err)),err.toString());
        assertTrue(err.toString().contains(message),err.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected==3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        for (String s : List.of("neighbors.tsv","imputed.tsv","hits.tsv","query.bin","reference.bin","work"))
            assertFalse(Files.exists(out.resolve(s)),s);
    }

    @Test void paperDefaultDoesNotShrinkSilently() throws IOException {
        invalid(2,"at least k",REF,QUERY,null);
    }
    @Test void incompatibleColumnOrder() throws IOException {
        invalid(2,"identical",REF,QUERY.replace("a\tb","b\ta"),null,"--k","2");
    }
    @Test void duplicateCell() throws IOException {
        invalid(2,"Duplicate",REF.replace("NA","007"),QUERY,null,"--k","2");
    }
    @Test void nonfiniteInput() throws IOException {
        invalid(2,"finite",REF,QUERY.replace("-1.5","NaN"),null,"--k","2");
    }
    @Test void outOfRange() throws IOException {
        invalid(2,"Rescale",REF,QUERY.replace("-1.5","1e99"),null,"--k","2");
    }
    @Test void absentPythonAndReorderedCounts() throws IOException {
        invalid(3,"missing-python",REF,QUERY,COUNTS,"--k","2","--jobs","1");
    }
    @Test void forbidOverlappingFeature() throws IOException {
        invalid(2,"reference-only",REF,QUERY,COUNTS.replace("\tc","\ta"),"--k","2");
    }
    @Test void unalignedCountCells() throws IOException {
        invalid(2,"Missing reference cells",REF,QUERY,"cell\tc\nNA\t2\n","--k","2");
    }
    @Test void duplicateCountCells() throws IOException {
        invalid(2,"duplicate reference",REF,QUERY,COUNTS.replace("007","NA"),"--k","2");
    }
    @Test void rawIntegerCountsRequired() throws IOException {
        invalid(2,"nonnegative integer",REF,QUERY,COUNTS.replace("\t2","\t0.5"),"--k","2");
    }
    @Test void checkEuclideanRatherThanSquaredDistance() throws IOException {
        float[] a = {0,0}, b = {3,4};
        AnnoyCli.checkDistance(a,b,5);
        AnnoyCli.checkDistance(a,a,0);
        assertThrows(IOException.class,() -> AnnoyCli.checkDistance(a,b,25));
        assertThrows(IOException.class,() -> AnnoyCli.checkDistance(a,a,1e-15));
        assertThrows(IOException.class,() -> AnnoyCli.checkDistance(a,b,Double.NaN));
        assertThrows(IOException.class,() -> AnnoyCli.checkDistance(a,b,-5));
    }
}
