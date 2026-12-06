/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.*;
import com.google.gson.*;

final class IntogenSource {
    static final String COMMIT="ac28bb1326985aa49103914ef3c6b8474e063d89";
    static final String HASH="2d0fa9ba7447f56b1580bb89c22e62a08d6d1e5df4c4313b965522b9ce89f2b9";
    private static final String PREFIX="/org/jlinalg/omics/intogen/";
    private IntogenSource() {}

    private static byte[] resource(String file) throws IOException {
        try(var stream=IntogenSource.class.getResourceAsStream(PREFIX+file)) {
            if(stream==null) throw new IOException("Missing packaged resource "+file);
            return stream.readAllBytes();
        }
    }

    static void unpack(Path dest) throws Exception {
        byte[] archive=resource("v2023.zip");
        var digest=MessageDigest.getInstance("SHA-256");
        if (!HexFormat.of().formatHex(digest.digest(archive)).equals(HASH)) throw new IOException("The v2023 source bundle checksum differs");
        Files.createDirectories(dest);
        try (var zip=new ZipInputStream(new ByteArrayInputStream(archive))) {
            for (var member=zip.getNextEntry();member!=null;member=zip.getNextEntry()) {
                Path file=dest.resolve(member.getName()).normalize();
                if(!file.startsWith(dest) || member.isDirectory()) throw new IOException("Invalid bundled source member "+member.getName());
                Files.createDirectories(file.getParent());
                Files.copy(zip,file);
            }
        }
    }

    static void prepareCombination(Path source,Path work) throws IOException {
        var module=source.resolve("combination/intogen_combination");
        var hashes=new TreeMap<String,String>();
        try(var walk=Files.walk(module)) {
            for (var file:walk.filter(Files::isRegularFile).toList()) {
                String name=module.relativize(file).toString().replace('\\','/');
                if (name.endsWith(".py") || name.endsWith(".cfg")) hashes.put(name,FollowupSupport.hash(file));
            }
        }
        Files.writeString(work.resolve("module-hashes.json"),new Gson().toJson(hashes));
        Files.write(work.resolve("combine_driver.py"),resource("combine_driver.py"));
    }
}
