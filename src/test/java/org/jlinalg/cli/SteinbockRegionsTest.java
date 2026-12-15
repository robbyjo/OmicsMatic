/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SteinbockRegionsTest {
    @TempDir Path temp;

    @Test void asymmetricRegionUsesPopulationMomentsAndRowColumnCoordinates() {
        int[] mask = {
            0, 0, 0, 0, 7,
            0, 7, 7, 0, 0,
            7, 7, 0, 0, 0,
            7, 7, 0, 0, 0
        };
        var r = SteinbockRegions.measure(5, 4, mask).get(0);
        assertEquals(7, r.object());
        assertEquals(7, r.area());
        assertEquals(12.0 / 7, r.centroid0());
        assertEquals(9.0 / 7, r.centroid1());
        assertEquals(6.255815855929292, r.majorAxisLength(), 1e-12);
        assertEquals(1.991684913089969, r.minorAxisLength(), 1e-12);
        assertEquals(0.947965412897808, r.eccentricity(), 1e-12);
    }

    @Test void groupsDisconnectedPixelsByLabelAndSortsSparseUnsignedIds() {
        int[] mask = {-1, 2, Integer.MIN_VALUE, 0, 2};
        var objects = SteinbockRegions.measure(5, 1, mask);
        assertEquals(List.of(2L, 2147483648L, 4294967295L),
                objects.stream().map(SteinbockRegions.Region::object).toList());
        var pair = objects.get(0);
        assertEquals(2, pair.area());
        assertEquals(2.5, pair.centroid1());
        assertEquals(6, pair.majorAxisLength());
        assertEquals(0, pair.minorAxisLength());
        assertEquals(1, pair.eccentricity());
        var singleton = objects.get(1);
        assertEquals(0, singleton.majorAxisLength());
        assertEquals(0, singleton.minorAxisLength());
        assertEquals(0, singleton.eccentricity());
    }

    @Test void isotropicRegionExcludesHolesAndProducesZeroEccentricity() {
        var r = SteinbockRegions.measure(3, 3, new int[]{1,1,1, 1,0,1, 1,1,1}).get(0);
        assertEquals(8, r.area());
        assertEquals(1, r.centroid0());
        assertEquals(1, r.centroid1());
        assertEquals(4 * Math.sqrt(0.75), r.majorAxisLength(), 1e-14);
        assertEquals(r.majorAxisLength(), r.minorAxisLength());
        assertEquals(0, r.eccentricity());
    }

    @Test void translatesThinSlopingObjectsWithoutLossOfPrecision() {
        int width = 160001;
        int[] mask = new int[width * 3];
        for (int y = 0; y < 3; y++) {
            mask[y * width + y] = 1;
            mask[y * width + width - 3 + y] = 65536;
        }
        var objects = SteinbockRegions.measure(width, 3, mask);
        var near = objects.get(0);
        var far = objects.get(1);
        assertEquals(1, far.centroid0());
        assertEquals(width - 2, far.centroid1());
        assertEquals(4 * Math.sqrt(4.0 / 3), far.majorAxisLength(), 1e-14);
        assertEquals(0, far.minorAxisLength());
        assertEquals(1, far.eccentricity());
        assertEquals(near.majorAxisLength(), far.majorAxisLength());
        assertEquals(near.minorAxisLength(), far.minorAxisLength());
    }

    @Test void writesDefaultSteinbockCsvIncludingEmptyMaskHeader() throws Exception {
        Path out = temp.resolve("regions.csv");
        String header = "Object,area,centroid-0,centroid-1,axis_major_length,axis_minor_length,eccentricity";
        SteinbockRegions.write(out, SteinbockRegions.measure(3, 1, new int[3]));
        assertEquals(List.of(header), Files.readAllLines(out));
        SteinbockRegions.write(out, SteinbockRegions.measure(3, 1, new int[]{0, 0, 8}));
        assertEquals(List.of(header, "8,1.0,0.0,2.0,0.0,0.0,0.0"), Files.readAllLines(out));
    }

    @Test void rejectsInvalidShapeAndNullMask() {
        assertThrows(IllegalArgumentException.class, () -> SteinbockRegions.measure(-2, 3, new int[6]));
        assertThrows(IllegalArgumentException.class, () -> SteinbockRegions.measure(0, 0, new int[0]));
        assertThrows(IllegalArgumentException.class, () -> SteinbockRegions.measure(65536, 65536, new int[0]));
        assertThrows(IllegalArgumentException.class, () -> SteinbockRegions.measure(2, 3, new int[5]));
        assertThrows(IllegalArgumentException.class, () -> SteinbockRegions.measure(2, 3, null));
    }
}
