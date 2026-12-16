/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GeoMxPatientContrastTest {
    @TempDir Path tmp;
    private static GeoMxPatientModel.Patient patient(int group, double... y) {
        var patient = new GeoMxPatientModel.Patient(group);
        for (double value : y) patient.add(value);
        return patient;
    }

    @Test void unbalancedRepeatedMeasuresMatchIndependentLmerTestFit() {
        var data = List.of(patient(0,1,2,3),patient(0,5,6),patient(0,4,6,5),
                patient(1,8,9),patient(1,5,4,6),patient(1,8,6));
        var fit = GeoMxPatientModel.fit(data);
        assertEquals("ok",fit.status());
        assertEquals(-2.658068130277146,fit.effect(),1e-6);
        assertEquals(1.502100848914043,fit.se(),1e-6);
        assertEquals(4.057024395134560,fit.df(),2e-5);
        assertEquals(0.150507791773106,fit.p(),2e-6);
        assertEquals(2.971043181022737,fit.patientVariance(),1e-5);
        assertEquals(0.996546511883980,fit.residualVariance(),1e-6);
        var sensitivity = GeoMxPatientModel.sensitivity(data);
        assertEquals(-8.0/3,sensitivity.balanced(),1e-12);
        assertEquals(-43.0/12,sensitivity.minimum(),1e-12);
        assertEquals(-19.0/12,sensitivity.maximum(),1e-12);
    }

    @Test void boundaryRetainsOrdinaryResidualDegreesOfFreedomAndZeroFixedEffect() {
        var data = List.of(patient(0,1,3),patient(0,3,1),patient(1,3,1),patient(1,1,3));
        var fit = GeoMxPatientModel.fit(data);
        assertEquals("boundary-zero-patient-variance",fit.status());
        assertEquals(0,fit.effect());
        assertEquals(1,fit.p());
        assertEquals(6,fit.df());
        assertEquals(0,fit.patientVariance());
    }

    @Test void unidentifiableAndConstantFitsRemainExplicit() {
        var single = List.of(patient(0,0),patient(0,1),patient(1,0),patient(1,2));
        assertEquals("no-repeated-observations",GeoMxPatientModel.fit(single).status());
        var constant = List.of(patient(0,1,1),patient(0,2,2),patient(1,1,1),patient(1,3,3));
        assertEquals("zero-within-patient-variation",GeoMxPatientModel.fit(constant).status());
        assertEquals("insufficient-patients",GeoMxPatientModel.fit(single.subList(1,4)).status());
    }

    private int execute(String dest, String... extra) {
        var args = new ArrayList<>(List.of("patient-contrast","--counts",tmp.resolve("counts").toString(),
                "--metadata",tmp.resolve("meta").toString(),"--out",tmp.resolve(dest).toString(),
                "--numerator","A","--denominator","B","--stratum-column","cell"));
        args.addAll(List.of(extra));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return GeoMxPatientContrast.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void metadataJoinsByNameAndMissingCellsRetainIncompleteStrata() throws Exception {
        Files.writeString(tmp.resolve("meta"),"SampleID\tPatientID\tGroup\tcell\n"
                + "q\tp1\tA\tx\nr\tp1\tA\tx\ns\tp2\tA\tx\nt\tp3\tB\tx\nu\tp4\tB\tx\nv\tp5\tC\tx\n");
        Files.writeString(tmp.resolve("counts"),"\tu\tt\ts\tr\tq\tv\nz\t16\t8\t4\t2\t1\t0\nw\tNA\t\t4\t2\t1\t3\n");
        assertEquals(0,execute("run","--transform","log2"));
        var rows = Files.readAllLines(tmp.resolve("run/contrasts.tsv"));
        assertEquals(3,rows.size());
        var z = rows.get(1).split("\t");
        assertEquals("3",z[4]);
        assertEquals("2",z[5]);
        assertEquals(-2.25,Double.parseDouble(z[15]),1e-12);
        var w = rows.get(2).split("\t");
        assertEquals("insufficient-patients",w[8]);
        assertEquals("NA",w[9]);
        assertEquals("NA",w[15]);
        assertTrue(Files.readString(tmp.resolve("run/WARNINGS.md")).contains("2 missing"));
        assertEquals(2,execute("run","--transform","log2"));
    }

    @Test void conflictingPatientGroupsAndInvalidLogValuesFailWithoutPartialResults() throws Exception {
        Files.writeString(tmp.resolve("counts"),"feature\tq\tr\nz\t0\t5\n");
        Files.writeString(tmp.resolve("meta"),"SampleID\tPatientID\tGroup\tcell\nq\tp\tA\tx\nr\tp\tB\tx\n");
        assertEquals(2,execute("bad-group"));
        assertFalse(Files.exists(tmp.resolve("bad-group/contrasts.tsv")));
        Files.writeString(tmp.resolve("meta"),"SampleID\tPatientID\tGroup\tcell\nq\tp\tA\tx\nr\tu\tB\tx\n");
        assertEquals(2,execute("bad-log","--transform","log2"));
        assertTrue(Files.readString(tmp.resolve("bad-log/WARNINGS.md")).contains("Undefined log2"));
    }
}
