/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Shapeit4OriginalTest {
    private static final String UNKNOWN = "1".repeat(64);
    private static final String OLD_BANNER = "SHAPEIT\n  * Version : 4.1.2\n";
    private final Map<String,Object> manifest = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();
    @TempDir Path temporary;

    private String build(String version) {
        return Shapeit4Original.BUILDS.entrySet().stream().filter(e -> e.getValue().equals(version))
                .findFirst().orElseThrow().getKey();
    }

    @Test void identicalBannersAreDisambiguatedByVerifiedBuild() throws IOException {
        for (String v : List.of("4.1.2", "4.1.3")) {
            Shapeit4Original.verifyRelease(v, build(v), OLD_BANNER, null, manifest, warnings);
            assertEquals(v, manifest.get("runtime_release"));
            assertEquals("checksum of verified upstream source build", manifest.get("identity_evidence"));
        }
        assertThrows(VariantScoreAnalysis.Unavailable.class, () ->
                Shapeit4Original.verifyRelease("4.1.2", build("4.1.3"), OLD_BANNER, null, manifest, warnings));
    }

    @Test void callerPinnedAmbiguousRuntimeCannotClaimAnExactRelease() throws IOException {
        for (String expected : List.of("4.1.2", "4.1.3")) {
            assertThrows(VariantScoreAnalysis.Unavailable.class, () ->
                    Shapeit4Original.verifyRelease(expected, UNKNOWN, OLD_BANNER, UNKNOWN, manifest, warnings));
        }
        assertThrows(VariantScoreAnalysis.Unavailable.class, () ->
                Shapeit4Original.verifyRelease("4.1.x", UNKNOWN, OLD_BANNER, null, manifest, warnings));
        Shapeit4Original.verifyRelease("4.1.x", UNKNOWN, OLD_BANNER, UNKNOWN, manifest, warnings);
        assertFalse(manifest.containsKey("runtime_release"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("unresolved")));
    }

    @Test void mismatchedPinOrBannerCannotPassReleaseCheck() {
        assertThrows(IOException.class, () -> Shapeit4Original.verifyRelease("4.1.x", UNKNOWN,
                OLD_BANNER, "a".repeat(64), manifest, warnings));
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> Shapeit4Original.verifyRelease(
                "4.2.2", build("4.2.2"), OLD_BANNER, null, manifest, warnings));
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> Shapeit4Original.verifyRelease(
                "4.2.2", UNKNOWN, "different program 4.2.2", null, manifest, warnings));
    }

    @Test void uniqueVersionBannerAndKnownChecksumHaveDistinctProvenance() throws IOException {
        String banner = "SHAPEIT\n  * Version : 4.2.2\n";
        Shapeit4Original.verifyRelease("4.2.2", UNKNOWN, banner, null, manifest, warnings);
        assertEquals("executable version banner", manifest.get("identity_evidence"));
        Shapeit4Original.verifyRelease("4.2.2", build("4.2.2"), banner, null, manifest, warnings);
        assertEquals("checksum of verified upstream source build", manifest.get("identity_evidence"));
    }

    @Test void absentExecutableIsActionableAndProducesNoScience() {
        var e = assertThrows(VariantScoreAnalysis.Unavailable.class, () -> Shapeit4Original.run(
                Map.of("expected-version", "4.1.2"), temporary, manifest, warnings));
        assertTrue(e.getMessage().contains("--executable"));
        assertFalse(java.nio.file.Files.exists(temporary.resolve("phased.vcf.gz")));
    }
}
