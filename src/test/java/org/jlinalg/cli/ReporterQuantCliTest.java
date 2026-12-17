/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class ReporterQuantCliTest {
    @TempDir Path root;
    static final String METADATA="Protein IDs\tUnique peptides\tReverse\tPotential contaminant\tOnly identified by site\n"+
            "A;B\t1\t\t\t\nC\t2\t+\t\t\n";
    static final String ASSIGNED="spectrum\tprotein_id\tpif\ns1\tA;B\t0.7\ns2\tC\t0.69\n";
    static final String PEAKS="spectrum\tmz\tintensity\n";
    static final String SIGNAL="s1\t126.127726\t90\ns1\t127.131081\t10\ns2\t131.138180\t15\n";
    static final String LOT="channel\tminus2\tminus1\tplus1\tplus2\n126\t0\t0\t10\t0\n"+
            "127N\t0\t0\t0\t0\n127C\t0\t0\t0\t0\n128N\t0\t0\t0\t0\n128C\t0\t0\t0\t0\n"+
            "129N\t0\t0\t0\t0\n129C\t0\t0\t0\t0\n130N\t0\t0\t0\t0\n130C\t0\t0\t0\t0\n131\t0\t0\t0\t0\n";
    static final String MEASUREMENT="sample\tprotein_id\tmeasurement\tintensity\n";
    static final String COUNTS="Protein IDs\tobservable_peptides\nA\t4\nB\t2\n";

    private String write(String name,String data) throws IOException {
        Path f=root.resolve(name);
        if (data!=null) Files.writeString(f,data);
        return f.toString();
    }

    private Path run(int status,String... args) throws IOException {
        var bytes=new ByteArrayOutputStream();
        try (var output=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int actual=ReporterQuantCli.run(args,output,output);
            assertEquals(status,actual,bytes.toString(StandardCharsets.UTF_8));
        }
        Path result=root.resolve("result");
        if (status!=0) {
            String marker=status==2?"FAIL2":"SKIP3";
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains(marker));
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(marker));
            assertFalse(Files.exists(result.resolve("protein-groups.tsv")));
            assertFalse(Files.exists(result.resolve("reporters.tsv")));
        }
        return result;
    }

    private Path tmt(int status,String peaks,String assignments,String lot,String basis,String metadata) throws IOException {
        return run(status,"tmt","--input",write("peaks",PEAKS+peaks),"--proteins",write("metadata",metadata),
                "--correction",write("lot",lot),"--assignments",write("assigned",assignments),
                "--basis",basis,"--min-pif","0.7","--out",root.resolve("result").toString());
    }
    private Path ibaq(int status,String measurements,String proteins) throws IOException {
        return run(status,"ibaq","--input",write("intensities",MEASUREMENT+measurements),
                "--proteins",write("counts",proteins),"--out",root.resolve("result").toString());
    }

    @Test void correctionAndPifCutoff() throws Exception {
        Path out=tmt(0,SIGNAL,ASSIGNED,LOT,"total",METADATA);
        var table=Files.readAllLines(out.resolve("protein-groups.tsv"));
        var row=table.get(1).split("\t");
        assertEquals("A;B",row[0]);
        assertEquals(100,Double.parseDouble(row[5]),1e-10);
        assertEquals(0,Double.parseDouble(row[7]),1e-10);
        assertTrue(table.get(2).startsWith("C\t2\t+\t\t\tNA\t"));
        assertTrue(Files.readString(out.resolve("spectra.tsv")).contains("below_pif"));
    }

    @Test void relativePercentageAndNonnegativeBoundary() throws Exception {
        Path out=tmt(0,"s1\t126.127726\t100\n",ASSIGNED,LOT,"relative",METADATA);
        var table=Files.readAllLines(out.resolve("protein-groups.tsv"));
        var row=table.get(1).split("\t");
        assertEquals(11000.0/101,Double.parseDouble(row[5]),1e-10);
        assertEquals(0,Double.parseDouble(row[7]),1e-10);
    }

    @Test void strictToleranceNearestLowerTieAndZeroSuppression() throws Exception {
        String peaks="s1\t126.127726\t0\ns1\t126.128726\t15\ns1\t126.126726\t13\n"+
                "s1\t126.125726\t500\ns1\t127.127761\t21\ns1\t131.135180\t10\n";
        Path out=tmt(0,peaks,ASSIGNED,LOT,"total",METADATA);
        var rows=Files.readAllLines(out.resolve("reporters.tsv"));
        assertTrue(rows.get(1).contains("\t126.126726\t3\t13.0\t"));
        assertTrue(rows.get(2).contains("\tNA\t0\t0.0\t"));
        assertTrue(rows.get(10).contains("\tNA\t0\t0.0\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("multiple-peak"));
    }

    @Test void absenceOfUsableSpectraIsProminent() throws Exception {
        Path out=tmt(0,"s1\t119\t12\n",ASSIGNED,LOT,"total",METADATA);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO SPECTRA RETAINED"));
    }

    @Test void ibaqPreservesMissingAndZeroSeparately() throws Exception {
        Path out=ibaq(0,"s\tA\t1\t25\ns\tA\t2\t15\nt\tB\t1\t0\nt\tA\t2\tNA\n",COUNTS);
        assertEquals(List.of("Protein IDs\ts\tt","A\t10.0\tNA","B\tNA\t0.0"),
                Files.readAllLines(out.resolve("protein-groups.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"totalX","none","ratio"})
    void unknownBasis(String basis) throws Exception { tmt(2,SIGNAL,ASSIGNED,LOT,basis,METADATA); }
    @ParameterizedTest @ValueSource(strings={"-1","100","101","NaN","NA"})
    void invalidImpurity(String value) throws Exception {
        tmt(2,SIGNAL,ASSIGNED,LOT.replace("\t10\t","\t"+value+"\t"),"total",METADATA);
    }
    @Test void missingLot() throws Exception { tmt(3,SIGNAL,ASSIGNED,null,"total",METADATA); }
    @Test void duplicateAssignment() throws Exception {
        tmt(2,SIGNAL,ASSIGNED+"s1\tC\t0.9\n",LOT,"total",METADATA);
    }
    @Test void singularLot() throws Exception {
        tmt(2,SIGNAL,ASSIGNED,LOT.replace("\t10\t","\t50\t").replace("127C\t0\t0","127C\t0\t50"),"total",METADATA);
    }
    @Test void duplicateChannel() throws Exception {
        tmt(2,SIGNAL,ASSIGNED,LOT.replace("127C","127N"),"total",METADATA);
    }
    @Test void unassignedSpectrum() throws Exception {
        tmt(2,SIGNAL+"s3\t126\t5\n",ASSIGNED,LOT,"total",METADATA);
    }
    @Test void invalidMetadata() throws Exception {
        tmt(2,SIGNAL,ASSIGNED,LOT,"total",METADATA.replace("+","Y"));
    }
    @ParameterizedTest @ValueSource(strings={"-0.1","NaN","1.01","75"})
    void invalidPif(String value) throws Exception {
        tmt(2,SIGNAL,ASSIGNED.replace("0.7",value),LOT,"total",METADATA);
    }
    @ParameterizedTest @ValueSource(strings={"bad","0","-1","2.5"})
    void invalidDenominator(String count) throws Exception {
        ibaq(2,"s\tA\tf\t100\n",COUNTS.replace("4",count));
    }
    @ParameterizedTest @ValueSource(strings={"s\tA\t1\t4\ns\tB\t1\t20","s\tD\t1\t2","s\tB\t1\t-2",
            "s\tA\t1\tNaN","s\tA\t1\t1e308\ns\tA\t2\t1e308","protein_id\tA\t1\t1"})
    void invalidMeasurement(String measurements) throws Exception { ibaq(2,measurements+"\n",COUNTS); }
}
