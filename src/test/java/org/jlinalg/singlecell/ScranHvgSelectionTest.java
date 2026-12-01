package org.jlinalg.singlecell;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScranHvgSelection.*;

class ScranHvgSelectionTest {
    @Test void defaultSelectsStrictlyPositiveVarianceAndKeepsOriginalTieOrder() {
        double[] values = {2, -1, 0, 2, Double.NaN, 4};
        double[] before = values.clone();
        assertArrayEquals(new int[]{5, 0, 3}, indices(values, null, Options.defaults()));
        assertArrayEquals(before, values);
    }

    @Test void fdrIsInclusiveAndProportionUsesTheFilteredPopulation() {
        double[] values = {100, 9, 8, 7, 6, 5, 4, 3, 2, 1};
        double[] fdr = {.06, .05, .04, .03, .02, Double.NaN, .2, .2, .2, .2};
        var options = new Options(null, .5, 0.0, .05);
        assertArrayEquals(new int[]{1, 2}, indices(values, fdr, options));
    }

    @Test void tiesToEvenRoundingAndMaximumOfCountAndProportionArePreserved() {
        double[] values = {7, 6, 5, 4, 3, 2, 1};
        assertEquals(4, indices(values, null, new Options(null, .5, 0.0, null)).length);
        assertEquals(2, indices(new double[]{5, 4, 3, 2, 1}, null,
                new Options(null, .5, 0.0, null)).length);
        assertEquals(6, indices(values, null, new Options(6, .5, 0.0, null)).length);
    }

    @Test void negativeHeadCountsExcludeTheSortedTailWithoutReinterpretingTheOption() {
        double[] values = {1, 3, 2};
        assertArrayEquals(new int[]{1, 2}, indices(values, null, new Options(-1, null, null, null)));
        assertArrayEquals(new int[0], indices(values, null, new Options(-4, null, null, null)));
        assertArrayEquals(new int[]{1}, indices(values, null, new Options(null, -.5, null, null)));
        assertArrayEquals(new int[0], indices(values, null, new Options(0, -.5, null, null)));
    }

    @Test void disabledFilterPreservesMissingLastInfinitiesAndSignedZeroTies() {
        double[] values = {Double.NaN, -0.0, 0.0, Double.POSITIVE_INFINITY,
                           Double.NEGATIVE_INFINITY, Double.NaN, 1};
        assertArrayEquals(new int[]{3, 6, 1, 2, 4, 0, 5},
                indices(values, null, new Options(null, null, null, null)));
        assertArrayEquals(new int[]{3, 6, 1, 2},
                indices(values, null, new Options(null, null, Double.NEGATIVE_INFINITY, null)));
    }

    @Test void exactNamesAreMappedWithoutIdentifierRepairAndEmptyInputIsAllowed() {
        assertArrayEquals(new String[]{"", "gene.版本", "gene.版本", null},
                names(new String[]{"gene.版本", "", "gene.版本", null},
                      new double[]{2, 3, 2, 1}, null, Options.defaults()));
        assertEquals(0, indices(new double[0], null, Options.defaults()).length);
        assertEquals(0, indices(new double[]{1, 2}, null, new Options(0, null, 0.0, null)).length);
    }

    @Test void incompleteAlignedInputsAndUndefinedArgumentsAreRefused() {
        assertThrows(IllegalArgumentException.class, () -> indices(new double[]{1}, new double[0], Options.defaults()));
        assertThrows(IllegalArgumentException.class, () -> indices(new double[]{1}, null, new Options(null, null, 0.0, .05)));
        assertThrows(IllegalArgumentException.class, () -> new Options(null, Double.NaN, 0.0, null));
        assertThrows(IllegalArgumentException.class, () -> new Options(null, Double.POSITIVE_INFINITY, 0.0, null));
        assertThrows(IllegalArgumentException.class, () -> new Options(null, null, Double.NaN, null));
        assertThrows(IllegalArgumentException.class, () -> new Options(null, null, null, Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> indices(new double[]{1, 2}, null,
                new Options(null, Double.MAX_VALUE, null, null)));
        assertThrows(IllegalArgumentException.class, () -> names(new String[0], new double[]{1}, null, Options.defaults()));
    }
}
