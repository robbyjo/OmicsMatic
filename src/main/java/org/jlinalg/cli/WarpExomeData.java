/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.net.URI;
import java.nio.file.*;
import java.util.*;

/** WDL File values resolve relative to the input document. Published output paths survive staging cleanup. */
final class WarpExomeData {
    private WarpExomeData() {}
    static final Gson JSON=new GsonBuilder().setPrettyPrinting().disableHtmlEscaping().serializeNulls().create();

    static JsonObject object(Path file) throws IOException {
        try (var reader=Files.newBufferedReader(file)) {
            var value=JsonParser.parseReader(reader);
            if (!value.isJsonObject()) throw new IOException("Expected a JSON object in "+file.getFileName());
            return value.getAsJsonObject();
        }
    }

    static void write(Path file,JsonElement data) throws IOException {
        try (var writer=Files.newBufferedWriter(file)) { JSON.toJson(data,writer); writer.write('\n'); }
    }

    static boolean remote(String value) {
        int sep=value.indexOf("://");
        return sep>0 && !value.substring(0,sep).equalsIgnoreCase("file");
    }

    private static Path resolve(Path base,String name) {
        return name.startsWith("file://") ? Path.of(URI.create(name)) : base.resolve(name).normalize().toAbsolutePath();
    }

    static JsonObject inputs(WarpExomeSource source,Path document,Map<String,String> local,List<String> warnings) throws IOException {
        JsonObject raw=object(document),bound=new JsonObject();
        for (var field : source.spec.getAsJsonObject("inputs").entrySet()) {
            String key=source.workflow+"."+field.getKey();
            if (field.getValue().getAsJsonObject().get("required").getAsBoolean() &&
                    (!raw.has(key) || raw.get(key).isJsonNull()))
                throw new IOException("Required workflow input missing: "+key);
        }
        for (var e : raw.entrySet()) {
            String key=e.getKey();
            String type=source.inputType(key.split("\\."));
            if (type==null) {
                if (!key.startsWith(source.workflow+".")) throw new IOException("Input key must start with "+source.workflow+". : "+key);
                if (key.indexOf('.',source.workflow.length()+1)<0) throw new IOException("Unexpected workflow input "+key);
                warnings.add("Check the engine diagnostics for the unrecognized nested input "+key+". Supply absolute paths for backend-specific overrides.");
                bound.add(key,e.getValue()); continue;
            }
            bound.add(key,bind(source,document.getParent(),type,key,e.getValue(),local));
        }
        return bound;
    }

    private static JsonElement bind(WarpExomeSource src,Path base,String type,String key,JsonElement value,Map<String,String> local) throws IOException {
        if (value.isJsonNull()) {
            if (type.endsWith("?")) return value;
            throw new IOException("Unexpected null at "+key);
        }
        if (type.endsWith("?")) type=type.substring(0,type.length()-1);
        if (type.equals("File")) {
            if (!value.isJsonPrimitive() || !value.getAsJsonPrimitive().isString()) throw new IOException("Expected File at "+key);
            String name=value.getAsString();
            if (remote(name)) return value;
            Path path=resolve(base,name);
            if (!Files.isRegularFile(path)) throw new NoSuchFileException("WDL input "+key+": "+path);
            if (!local.containsKey(path.toString())) local.put(path.toString(),FollowupSupport.hash(path));
            return new JsonPrimitive(path.toString());
        }
        if (type.startsWith("Array[")) {
            if (!value.isJsonArray()) throw new IOException("Expected an array at "+key);
            var result=new JsonArray();
            String member=type.substring(6,type.lastIndexOf(']'));
            for (var element : value.getAsJsonArray()) result.add(bind(src,base,member,key+"["+result.size()+"]",element,local));
            return result;
        }
        if (src.structs.has(type)) {
            if (!value.isJsonObject()) throw new IOException("Expected "+type+" object at "+key);
            JsonObject spec=src.structs.getAsJsonObject(type), result=value.getAsJsonObject().deepCopy();
            for (var f : spec.entrySet()) {
                String t=f.getValue().getAsString();
                if (!result.has(f.getKey())) {
                    if (!t.endsWith("?")) throw new IOException("Required "+type+" field missing: "+key+"."+f.getKey());
                } else result.add(f.getKey(),bind(src,base,t,key+"."+f.getKey(),result.get(f.getKey()),local));
            }
            for (String field : result.keySet()) {
                if (!spec.has(field)) throw new IOException("Unexpected "+type+" field: "+key+"."+field);
            }
            return result;
        }
        return value;
    }

    static JsonObject outputs(WarpExomeSource source,Path work,Path products,JsonObject raw,List<String> warnings) throws IOException {
        return outputs(source.workflow, source.spec.getAsJsonObject("outputs"), work, products, raw, warnings);
    }

    static JsonObject outputs(String workflow,JsonObject spec,Path work,Path products,JsonObject raw,List<String> warnings) throws IOException {
        var result=new JsonObject();
        var locations=new LinkedHashMap<Path,Path>();
        for (var f : spec.entrySet()) {
            String key=workflow+"."+f.getKey(),type=f.getValue().getAsString();
            JsonElement value=raw.get(key);
            if (value==null) throw new IOException("Cromwell omitted the declared output "+key);
            result.add(key,publish(work,products,locations,key,type,value,warnings));
        }
        if (result.size()!=raw.size()) throw new IOException("Cromwell returned outputs outside the pinned WDL contract");
        return result;
    }

    private static JsonElement publish(Path work,Path products,Map<Path,Path> groups,String key,String type,JsonElement value,List<String> warnings) throws IOException {
        if (value.isJsonNull()) {
            if (type.endsWith("?")) return value;
            throw new IOException("Required output "+key+" is null");
        }
        if (type.endsWith("?")) type=type.substring(0,type.length()-1);
        if (type.startsWith("Array[")) {
            if (!value.isJsonArray()) throw new IOException("Invalid output array "+key);
            var out=new JsonArray();
            String member=type.substring(6,type.lastIndexOf(']'));
            for (var item : value.getAsJsonArray()) out.add(publish(work,products,groups,key,member,item,warnings));
            return out;
        }
        if (!type.equals("File")) return value;
        if (!value.isJsonPrimitive() || !value.getAsJsonPrimitive().isString()) throw new IOException("Invalid File output "+key);
        String uri=value.getAsString();
        if (remote(uri)) {
            warnings.add("Cromwell published "+key+" to remote storage. The original URI is in outputs.json; verify its object generation and checksum before using it.");
            return value;
        }
        Path path=resolve(work,uri);
        if (!Files.isRegularFile(path)) throw new IOException("Cromwell reported missing output "+key+" at "+path);
        // Keep index sidecars with their file, and identical basenames from different shards apart.
        Path parent=path.getParent();
        Path group=groups.get(parent);
        if (group==null) {
            group=products.resolve("files").resolve(String.format(Locale.ROOT,"%04d",groups.size()+1));
            Files.createDirectories(group); groups.put(parent,group);
        }
        Path copy=group.resolve(path.getFileName());
        if (!Files.exists(copy)) {
            // Workflow outputs may be links into another task or a cache. Copy bytes to isolate the published result.
            Files.copy(path.toRealPath(),copy);
        }
        return new JsonPrimitive(products.relativize(copy).toString().replace('\\','/'));
    }
}
