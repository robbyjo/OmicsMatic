/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Map;

/** The unmodified standalone C release prints help but has no version command. */
final class FineStructureStandaloneRuntime {
    private FineStructureStandaloneRuntime() {}

    static final String PAINTER = "chromopainterv2";
    static final String COMBINER = "chromocombine-0.0.4";
    static final String COMMIT = "8431f656c9074459a6c5c51939b3b269887ace69";
    static final String SOURCE = "f5181e4827f3b9931f881bf13ae632ba7e41c664f7a24dadd079eff4ae7578d3";
    static final String QUALIFIED = "5c10bf0a260b562c20883f762911e4689d3b5174356aedb7cc1fecca51760fa3";

    static final String COMBINE_SOURCE = "24fb13ef17e333612df83c1d8f39c75c2c52a48d4cc2c520ba9b1179679fc86a";
    static final String COMBINE_BINARY = "50b4266f00eda46515d4247d669a52a7c4bf37b74a383aa4cc98ef8fed2a594a";

    static Map<String,String> identity(String release, Path executable, String digest, String help, int exit) throws IOException {
        boolean paint = release.equals(PAINTER);
        boolean menu = paint ? exit == 1 && help.contains("ChromoPainterv2") && help.contains("-g <geno.filein>") && help.contains("-iM")
            : exit == 0 && help.contains("Usage: chromocombine [OPTIONS]") && help.contains("Set the output file root");
        if (!menu) throw new NoSuchFileException("The installed executable does not report the expected standalone " + release + " help menu");
        String known = paint ? QUALIFIED : COMBINE_BINARY;
        String pinnedSource = paint ? SOURCE : COMBINE_SOURCE;
        String version = paint ? COMMIT : "0.0.4";
        if (digest.equals(known)) return Map.of("source_version",version,"source_sha256",pinnedSource,"binding","qualified-executable");
        Path installation = executable.getParent();
        if (installation.getFileName().toString().equals("bin")) installation = installation.getParent();
        Path source = installation.resolve(paint ? "source/ChromoPainterv2.c" : "chromocombine-0.0.4.tar.gz");
        Path receipt = installation.resolve(paint ? "ORIGINAL-BUILD.json" : "source-provenance.json");
        if (!Files.isRegularFile(source) || !Files.isRegularFile(receipt) || !pinnedSource.equals(FollowupSupport.hash(source)))
            throw new NoSuchFileException("This " + release + " build needs its pinned source and " + receipt.getFileName() + ". Restore a verified installation");
        try {
            var record = JsonParser.parseString(Files.readString(receipt)).getAsJsonObject();
            if (version.equals(record.get(paint ? "source_commit" : "release").getAsString()) && pinnedSource.equals(record.get("source_sha256").getAsString())
                    && digest.equals(record.get(paint ? "executable_sha256" : "binary_sha256").getAsString()))
                return Map.of("source_version",version,"source_sha256",pinnedSource,"binding","local-build-receipt");
        } catch (RuntimeException invalid) {
            throw new NoSuchFileException("Malformed " + receipt.getFileName() + ". Restore or rebuild the local original");
        }
        throw new NoSuchFileException("Standalone " + release + " receipt and local release bytes differ. Restore or rebuild the local original");
    }
}
