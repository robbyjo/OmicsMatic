/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.ZipInputStream;

/** Release-locked Broad WDL sources, thin task entry points and their typed input/output descriptions. */
final class WarpExomeSource {
    static final String BASE="/org/jlinalg/omics/warp-exome/";
    static final Map<String,String> HASH=Map.of(
            "3.0.0","8986d7c9cffbe360cc877e4656ddd82ab1e590f3d9ecb9dafd2e79905b949c3b",
            "3.0.4","ff732d1e9bf5ed038f5b21c99dcaf1152942c456b7980bfc301fc3135c470e4f");
    static final Map<String,String> COMMIT=Map.of(
            "3.0.0","02febb52a10c859918760a38b15fac6f7ef3eeea",
            "3.0.4","6d22b41e75a0486f5d15a183d40e5ba1053de33e");
    final String release,entry,workflow;
    final JsonObject spec,structs,calls;

    WarpExomeSource(Map<String,String> opts) throws IOException {
        release=FollowupSupport.required(opts,"release");
        if (!HASH.containsKey(release)) throw new IOException("Choose WARP --release 3.0.0 or 3.0.4");
        entry=opts.getOrDefault("entry","exome");
        var contract=JsonParser.parseString(new String(resource(release+"/contracts.json"),StandardCharsets.UTF_8)).getAsJsonObject();
        JsonObject entries=contract.getAsJsonObject("entries");
        if (!entries.has(entry)) throw new IOException("Unknown --entry "+entry+". Available entries: "+entries.keySet());
        spec=entries.getAsJsonObject(entry); structs=contract.getAsJsonObject("structs"); calls=contract.getAsJsonObject("calls");
        workflow=spec.get("workflow").getAsString();
    }

    private static byte[] resource(String name) throws IOException {
        try (var stream=WarpExomeSource.class.getResourceAsStream(BASE+name)) {
            if (stream==null) throw new IOException("The package is missing Broad workflow resource "+name);
            return stream.readAllBytes();
        }
    }

    Path unpack(Path directory) throws Exception {
        byte[] raw=resource(release+".zip");
        if (!HASH.get(release).equals(HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(raw))))
            throw new IOException("The Broad WDL source archive checksum differs");
        Files.createDirectories(directory);
        try (var zip=new ZipInputStream(new ByteArrayInputStream(raw))) {
            for (var z=zip.getNextEntry();z!=null;z=zip.getNextEntry()) {
                Path file=directory.resolve(z.getName()).normalize();
                if (!file.startsWith(directory) || z.isDirectory()) throw new IOException("Invalid packaged source member "+z.getName());
                Files.createDirectories(file.getParent()); Files.copy(zip,file);
            }
        }
        String filename=spec.get("file").getAsString();
        Path wdl=directory.resolve(filename);
        if (workflow.equals("WarpTask")) Files.write(wdl,resource(release+"/"+filename),StandardOpenOption.CREATE_NEW);
        if (!Files.isRegularFile(wdl)) throw new IOException("The selected source entry is absent");
        return wdl;
    }

    String inputType(String[] path) {
        if (path.length<2 || !path[0].equals(workflow)) return null;
        if (path.length==2) {
            JsonElement field=spec.getAsJsonObject("inputs").get(path[1]);
            return field==null ? null : field.getAsJsonObject().get("type").getAsString();
        }
        JsonObject current=calls.getAsJsonObject(workflow);
        for (int i=1;current!=null && i<path.length-1;i++) {
            JsonElement target=current.getAsJsonObject("calls").get(path[i]);
            current=target==null ? null : calls.getAsJsonObject(target.getAsString());
        }
        if (current==null) return null;
        JsonElement field=current.getAsJsonObject("fields").get(path[path.length-1]);
        return field==null ? null : field.getAsString();
    }
}
