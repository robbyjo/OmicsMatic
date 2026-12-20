/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.MaxQuantFragments.parse;

class MaxQuantFragmentsTest {
    // Independent public controls from PXD057390 MQ_txt.zip, msms.txt. The expected m/z
    // is the printed Masses value PLUS the signed Mass deviations [Da] from the same index.
    private static final double EPS = 1e-6;

    private static double mass(MaxQuantFragments.Peptide p, String match) throws IOException {
        var ion = p.calculate(match);
        assertTrue(ion.supported());
        assertEquals("OK", ion.status());
        assertTrue(ion.hypotheses().isEmpty());
        return ion.mass();
    }

    private static MaxQuantFragments.Peptide id52() throws IOException {
        return parse("AAAAAAGAGPEMVR", "_(Acetyl (Protein N-term))AAAAAAGAGPEM(Oxidation (M))VR_", 2, "Once");
    }

    @Test void recomputesTaggedLysineAndTerminalIonsInId0() throws IOException {
        String sequence = "AAAAAAAAAAAAAAAGAGAGAK";
        var p = parse(sequence, "_" + sequence + "_", 4, "None");
        assertEquals(376.275209251723 + 0.00052705987684476, mass(p,"y1"), EPS);
        assertEquals(430.286162074315 + 0.000138923584756867, mass(p,"y2-NH3"), EPS);
        assertEquals(372.244186062426 + 0.000250120773614526, mass(p,"b2"), EPS);
        assertEquals(577.329072605364 + 0.000909552436041849, mass(p,"b13(2+)"), EPS);
        assertEquals(2, p.calculate("b13(2+)").charge());
        assertEquals(1, p.calculate("b2").charge());
        assertEquals(27.99491462, mass(p,"b2") - mass(p,"a2"), EPS);
    }

    @Test void fixedCarbamidomethylAppliesOnlyInsideFragmentInId102() throws IOException {
        var p = parse("AAAAAVGNAVPCGAR", "_(Acetyl (Protein N-term))AAAAAVGNAVPCGAR_", 2, "None");
        assertEquals(303.177013687775 + 0.000516004625467303, mass(p,"y3"), EPS);
        assertEquals(463.207253599437 + 0.000924294363301215, mass(p,"y4"), EPS);
    }

    @Test void doesNotAssumeThatAnAcetylatedAmineAlsoCarriesATagInId1() throws IOException {
        var p = parse("AAAAAAAAAAGAAGGR", "_(Acetyl (Protein N-term))AAAAAAAAAAGAAGGR_", 2, "None");
        assertEquals(175.11892498317 + 0.0000271978304624554, mass(p,"y1"), EPS);
        var a2 = p.calculate("a2");
        assertFalse(a2.supported());
        assertEquals("AMBIGUOUS_NTERM_LABEL", a2.status());
        assertTrue(Double.isNaN(a2.mass()));
        assertEquals(List.of("ACETYL_ONLY", "ACETYL_PLUS_PROFILE_TAG"),
                a2.hypotheses().stream().map(MaxQuantFragments.Hypothesis::label).toList());
        assertEquals(157.0971541, a2.hypotheses().get(0).mass(), EPS);
        assertEquals(386.260153137433 - 0.000066890033110667, a2.hypotheses().get(1).mass(), EPS);
        var doubled = p.calculate("b3(2+)").hypotheses();
        assertEquals(229.162932 / 2, doubled.get(1).mass()-doubled.get(0).mass(), EPS);
    }

    @Test void distinguishesOxidationAndExplicitSulfoxideLossInId52() throws IOException {
        var p = id52();
        assertEquals(550.265153376712 + 0.000205044988092595, mass(p,"y4"), EPS);
        assertEquals(486.267224886038 - 0.000151904837593975, mass(p,"y4*"), EPS);
        assertEquals(257.161450278164 - 0.000633282464377771, mass(p,"y2-NH3"), EPS);
        assertEquals("STAR_WITHOUT_OXIDIZED_M", p.calculate("y2*").status());
        assertEquals(63.99828592 / 2, mass(p,"y4(2+)")-mass(p,"y4*(2+)"), EPS);
    }

    @Test void duplicateLossLabelsInId52HaveNoUniqueAssignment() throws IOException {
        var p = id52();
        var ammonia = p.calculate("y3-NH3");
        assertFalse(ammonia.supported());
        assertTrue(Double.isNaN(ammonia.mass()));
        assertEquals("AMBIGUOUS_OXIDIZED_LOSS", ammonia.status());
        assertEquals(404.19637477534 - 0.00015855134006415, ammonia.hypotheses().get(0).mass(), EPS);
        assertEquals(340.197787309651 + 0.000143473849107068, ammonia.hypotheses().get(1).mass(), EPS);
        var water = p.calculate("y9-H2O");
        assertEquals("AMBIGUOUS_OXIDIZED_LOSS", water.status());
        assertEquals(885.423648427711 + 0.00106418248947193, water.hypotheses().get(0).mass(), EPS);
        assertEquals(821.42692403385 - 0.000496864150363763, water.hypotheses().get(1).mass(), EPS);
        var both = p.calculate("b12-H2O");
        assertEquals("AMBIGUOUS_NTERM_AND_OXIDIZED_LOSS", both.status());
        assertEquals(4, both.hypotheses().size());
        assertTrue(Double.isNaN(both.mass()));
    }

    @Test void doesNotInventMissingLossOrModification() throws IOException {
        var p = parse("AMER", "_AM(Oxidation (M))ER_", 3, "None");
        var unoxidized = parse("AMER", "_AMER_", 3, "None");
        assertEquals(15.99491462, mass(p,"y3") - mass(unoxidized,"y3"), EPS);
        assertEquals(18.01056468, mass(p,"y3")-mass(p,"y3-H2O"), EPS);
        assertEquals("STAR_WITHOUT_LOSS_LEVEL", p.calculate("y3*").status());
        assertEquals("STAR_WITHOUT_OXIDIZED_M", unoxidized.calculate("y3*").status());
        var unknown = parse("AMER", "_AM(Oxidation (M))ER_", 3, "unknown");
        assertEquals("UNSUPPORTED_LOSS_LEVEL", unknown.calculate("y3-NH3").status());
        for (var ion : List.of(p.calculate("c2"), p.calculate("z2(2+)"), p.calculate("y1-H3PO4"))) {
            assertFalse(ion.supported());
            assertTrue(ion.status().startsWith("UNSUPPORTED_"));
            assertTrue(Double.isNaN(ion.mass()));
            assertTrue(ion.hypotheses().isEmpty());
        }
    }

    @Test void rejectsInvalidSequencesAndConflictingAnnotations() {
        for (String modified : List.of("AMER", "_AEMR_", "_AME_", "_AMERK_", "_A(Oxidation (M))MER_",
                "_AM(Oxidation (M))(Oxidation (M))ER_", "_AM(Acetyl (Protein N-term))ER_", "_AMER(extra)_"))
            assertThrows(IOException.class, () -> parse("AMER", modified, 2, "None"), modified);
        assertThrows(IOException.class, () -> parse("AXER", "_AXER_", 2, "None"));
        assertThrows(IOException.class, () -> parse("AMER", "_AMER_", 2, ""));
        assertThrows(IOException.class, () -> parse("AMER", "_AMER_", 0, "None"));
        assertThrows(IOException.class, () -> parse("AMER", "_AMER_", 8, "None"));
    }

    @Test void rejectsInvalidOrdinalsAndCharges() throws IOException {
        var p = parse("AMER", "_AMER_", 2, "None");
        for (String ion : List.of("", " y2", "b1;y2", "y0", "b4", "a01", "b1(0+)", "y2(3+)",
                "y999999999999", "b2(999999999999+)"))
            assertThrows(IOException.class, () -> p.calculate(ion), ion);
    }
}
