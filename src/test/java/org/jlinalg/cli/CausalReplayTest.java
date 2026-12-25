/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.CausalReplay.Terms;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CausalReplayTest {
    @TempDir Path dir;
    private final Map<List<String>,Integer> graph = new LinkedHashMap<>();
    private static final Map<String,Double> INPUTS = Map.of("A",1.0);
    private static final Map<String,Double> OUTPUTS = Map.of("C",-2.0);
    private static final Map<String,Double> WEIGHTS = Map.of("B",0.1);
    private static final String VERTICES = "node\nA\nB\nC\n_s\n_pert_c0\n_meas_c0\n_t\n";
    private static final String EDGES = "source\ttarget\tsign\nA\tB\t1\nB\tC\t-1\n"
            + "_s\t_pert_c0\t1\n_pert_c0\tA\t1\nC\t_meas_c0\t-1\n_meas_c0\t_t\t1\n"
            + "\t_s\t0\n_t\t\t0\n";
    private static final String FITS = """
            source\tsource_type\tsource_weight\tsource_pred_val\ttarget\ttarget_type\ttarget_weight\ttarget_pred_val\tedge_type\tedge_pred_val\tseed
            A\tinput\t1\t1\tB\tunmeasured\t0\t1\t1\t1\t0
            B\tunmeasured\t0\t1\tC\toutput\t-2\t-1\t-1\t-1\t0
            _s\tunmeasured\t0\t1\t_pert_c0\tunmeasured\t0\t1\t1\t1\t0
            _pert_c0\tunmeasured\t0\t1\tA\tunmeasured\t0\t1\t1\t1\t0
            C\tunmeasured\t0\t-1\t_meas_c0\tunmeasured\t0\t1\t-1\t1\t0
            \tunmeasured\t0\t0\t_s\tunmeasured\t0\t1\t0\t1\t0
            """;
    // Independent NumPy default_rng(0). Edge draws 6 and 8 contribute zero.
    private static final double JITTER = 0.008184808436607271;
    private static final double NOISE = 0.08782810250690587;

    private DataOutputStream stream(String name) throws IOException {
        return new DataOutputStream(new GZIPOutputStream(Files.newOutputStream(dir.resolve(name+".bin.gz"))));
    }

    private void states(double indicator, double flow, boolean incomplete) throws IOException {
        try (var out = stream("states")) {
            out.writeInt(0);
            out.writeInt(7);
            out.writeInt(8);
            for (int v : new int[]{1,1,-1,1,1,1,0}) pair(out,v);
            for (int i=0; i<8; i++) {
                out.writeDouble(i==0 ? indicator : 1);
                if (i==7 && incomplete) return;
                out.writeDouble(i==0 ? flow : .002);
            }
        }
    }

    private static void pair(DataOutputStream out,int value) throws IOException {
        out.writeDouble(Math.max(value,0));
        out.writeDouble(Math.max(-value,0));
    }

    @BeforeEach void setup() throws IOException {
        graph.put(List.of("A","B"),1);
        graph.put(List.of("B","C"),-1);
        graph.put(List.of("A","D"),1); // dead end
        graph.put(List.of("E","C"),1); // unreachable source
        Files.writeString(dir.resolve("vertices.tsv"),VERTICES);
        Files.writeString(dir.resolve("edges.tsv"),EDGES);
        Files.writeString(dir.resolve("fits.tsv"),FITS);
        try (var out = stream("signals")) {
            out.writeInt(1);
            out.writeInt(0);
            out.writeInt(8);
            for (int s : new int[]{1,-1,1,1,1,0,1,0}) pair(out,s);
        }
        states(1,.002,false);
    }

    private CausalTopology topology() throws IOException {
        return CausalTopology.read(dir,graph,INPUTS,OUTPUTS);
    }

    private static Terms terms(double base) {
        return new Terms(.2*8 + base + JITTER + NOISE,0,8,base + JITTER,NOISE);
    }

    private void verify(Map<String,Double> weights, Terms terms) throws IOException {
        CausalReplay.verify(dir,topology(),INPUTS,OUTPUTS,weights,new Terms[]{terms});
    }

    @Test void checksAllComponentsIncludingFlowOnlyEdges() throws IOException {
        verify(WEIGHTS,terms(.1));
        var rows = Files.readAllLines(dir.resolve("objective-checks.tsv"));
        assertEquals(2,rows.size());
        assertEquals("seed\treplayed_loss\treplayed_edge\treplayed_node\treplayed_noise\treplayed_total"
                + "\tactive_unmeasured\tflows_without_signal\texported_signals",rows.get(0));
        String[] values = rows.get(1).split("\t");
        assertArrayEquals(new double[]{0,0,8,.1+JITTER,NOISE,terms(.1).total(),1,2,6},
                Arrays.stream(values).mapToDouble(Double::parseDouble).toArray(),1e-12);
    }

    @Test void missingWeightIsDistinctFromZero() throws IOException {
        verify(Map.of(),terms(10));
    }

    @Test void weightBelowCutoffGetsMaximumPenalty() throws IOException {
        verify(Map.of("B",Math.nextDown(.1)),terms(1));
    }

    @Test void cancellingLossAndNodeErrorsFailEvenAtSameTotal() {
        var t = terms(.1);
        var wrong = new Terms(t.total(),.05,8,.05+JITTER,NOISE);
        assertThrows(IOException.class,() -> verify(WEIGHTS,wrong));
    }

    @Test void acceptsTiedFirstAppearanceAndReorderedPriorEdges() throws IOException {
        Files.writeString(dir.resolve("vertices.tsv"),VERTICES.replace("A\nB","B\nA")
                .replace("_s\n_pert_c0","_pert_c0\n_s"));
        Files.writeString(dir.resolve("edges.tsv"),EDGES.replace("A\tB\t1\nB\tC\t-1","B\tC\t-1\nA\tB\t1"));
        var topology = topology();
        assertEquals(new CausalTopology.Edge(0,2,-1),topology.edges.get(0));
        assertEquals(new CausalTopology.Edge(4,3,1),topology.edges.get(2));
        assertEquals(new CausalTopology.Edge(-1,4,0),topology.edges.get(6));
    }

    @Test void rejectsUnreachableAndMisorderedVertices() throws IOException {
        for (String replacement : List.of("D\nC","B\nB","C\nB")) {
            Files.writeString(dir.resolve("vertices.tsv"),VERTICES.replace("B\nC",replacement));
            assertThrows(IOException.class,this::topology);
        }
    }

    @Test void rejectsIncorrectEdgesAndBoundaryLabels() throws IOException {
        for (String bad : List.of(EDGES.replace("A\tB\t1","B\tC\t-1"),EDGES.replace("B\tC\t-1","C\tB\t-1"),
                EDGES.replace("C\t_meas_c0\t-1","C\t_meas_c0\t1"),EDGES.replace("_t\t\t0","_s\t\t0"),
                EDGES.replace("\t_s\t0\n",""))) {
            Files.writeString(dir.resolve("edges.tsv"),bad);
            assertThrows(IOException.class,this::topology);
        }
    }

    private void rejectFit(String before,String after) throws IOException {
        String changed = FITS.replace(before,after);
        assertNotEquals(FITS,changed);
        Files.writeString(dir.resolve("fits.tsv"),changed);
        assertThrows(IOException.class,() -> verify(WEIGHTS,terms(.1)));
    }

    // The reverse edge carries .002 of flow in both cases. NumPy default_rng(0)
    // after one node draw gives these two noise sums for the nine augmented edges.
    private void circulation(int reverse) throws IOException {
        graph.put(List.of("C","B"),-1);
        Files.writeString(dir.resolve("edges.tsv"), EDGES.replace("_s\t_pert", "C\tB\t-1\n_s\t_pert"));
        if (reverse != 0) {
            Files.writeString(dir.resolve("fits.tsv"), FITS.replace("_s\tunmeasured\t0\t1\t_pert",
                    "C\tunmeasured\t0\t-1\tB\tunmeasured\t0\t1\t-1\t1\t0\n_s\tunmeasured\t0\t1\t_pert"));
        }
        try (var out = stream("states")) {
            out.writeInt(0); out.writeInt(7); out.writeInt(9);
            for (int v : new int[]{1,1,-1,1,1,1,0}) pair(out,v);
            for (int i=0; i<9; i++) {
                out.writeDouble(1);
                out.writeDouble(i == 1 ? .004 : .002);
            }
        }
        try (var out = stream("signals")) {
            out.writeInt(1); out.writeInt(0); out.writeInt(9);
            for (int s : new int[]{1,-1,reverse,1,1,1,0,1,0}) pair(out,s);
        }
        double noise = reverse == 0 ? .09187046821410662 : .1020357445693919;
        CausalSignals.verify(dir,new double[]{noise},new double[]{9},7,9);
        verify(WEIGHTS,new Terms(1.9+JITTER+noise,0,9,.1+JITTER,noise));
    }

    @Test void balancedInhibitoryCycleFailsDespiteCorrectCosts() {
        var failure = assertThrows(IOException.class, () -> circulation(1));
        assertTrue(failure.getMessage().contains("cycle") && failure.getMessage().contains("seed 0"),
                failure::getMessage);
    }

    @Test void balancedSilentReturnFlowIsLegal() throws IOException {
        circulation(0);
        assertTrue(Files.readAllLines(dir.resolve("objective-checks.tsv")).get(1).endsWith("\t1\t3\t6"));
    }

    private void uniformFlow(double amount) throws IOException {
        double indicator = 1.000005;
        try (var out = stream("states")) {
            out.writeInt(0); out.writeInt(7); out.writeInt(8);
            for (int v : new int[]{1,1,-1,1,1,1,0}) pair(out,v);
            for (int i=0; i<8; i++) {
                out.writeDouble(indicator);
                out.writeDouble(amount);
            }
        }
        double count = 8*indicator;
        verify(WEIGHTS,new Terms(.2*count+.1+JITTER+NOISE,0,count,.1+JITTER,NOISE));
    }

    @Test void indicatorResidualCannotRaiseFlowCapacity() throws IOException {
        uniformFlow(10.000005);
        var failure = assertThrows(IOException.class, () -> uniformFlow(10.00004));
        assertTrue(failure.getMessage().contains("flow"),failure::getMessage);
    }

    @Test void wrongEndpointWithSameSign() throws IOException {
        rejectFit("B\tunmeasured\t0\t1\tC","_s\tunmeasured\t0\t1\tC");
    }
    @Test void wrongTargetState() throws IOException {
        rejectFit("C\toutput\t-2\t-1","C\toutput\t-2\t1");
    }
    @Test void wrongMeasuredWeight() throws IOException {
        rejectFit("C\toutput\t-2","C\toutput\t-3");
    }
    @Test void wrongMeasuredRole() throws IOException {
        rejectFit("A\tinput\t1","A\tunmeasured\t1");
    }
    @Test void impossibleIndicator() throws IOException {
        states(0,.002,false);
        assertThrows(IOException.class,() -> verify(WEIGHTS,terms(.1)));
    }
    @Test void unbalancedFlow() throws IOException {
        states(1,.003,false);
        assertThrows(IOException.class,() -> verify(WEIGHTS,terms(.1)));
    }
    @Test void truncatedFlow() throws IOException {
        states(1,.002,true);
        assertThrows(IOException.class,() -> verify(WEIGHTS,terms(.1)));
    }
}
