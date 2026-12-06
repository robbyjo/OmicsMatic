/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

final class WashuTracks {
    private WashuTracks() {}

    record Category(String label,String color) {}
    record Track(String name,String type,Path path,Map<String,Category> categories,String color,String reverseColor,JsonObject config) {}
    record Selection(List<Track> tracks,List<String> warnings) {}

    static BufferedReader reader(Path path) throws IOException {
        var source=new BufferedInputStream(Files.newInputStream(path),65536);
        try {
            source.mark(2);
            boolean compressed=source.read()==0x1f && source.read()==0x8b;
            source.reset();
            InputStream decoded=compressed ? new GZIPInputStream(source,65536) : source;
            return new BufferedReader(new InputStreamReader(decoded,StandardCharsets.UTF_8),65536);
        } catch (Exception ex) { source.close(); throw ex; }
    }

    static boolean header(String line) {
        return line.isBlank() || line.startsWith("#") || line.equals("track") || line.startsWith("track ")
            || line.startsWith("browser ");
    }

    static Selection select(Map<String,String> opts,String genome) throws IOException {
        return select(opts,genome,false);
    }

    static Selection select(Map<String,String> opts,String genome,boolean preparation) throws IOException {
        if (opts.containsKey("bed")==opts.containsKey("tracks")) throw new IOException("Select either --bed FILE or --tracks HUB.json");
        if (opts.containsKey("bed")) {
            if (opts.containsKey("track-root") || opts.containsKey("track")) throw new IOException("--track-root and --track apply to a hub");
            Path f=WashuCli.file(opts,"bed");
            Map<String,Category> map=opts.containsKey("categories") ? categories(json(WashuCli.file(opts,"categories")).getAsJsonObject()) : Map.of();
            String name=opts.getOrDefault("name",f.getFileName().toString());
            String type=opts.getOrDefault("type","categorical");
            if(!Set.of("categorical","bed","longrange").contains(type) || !preparation && type.equals("longrange"))
                throw new IOException("Unsupported track type "+type);
            var config=new JsonObject();
            config.addProperty("type",type);config.addProperty("name",name);
            if(opts.containsKey("categories")) {
                if(!type.equals("categorical")) throw new IOException("Use --categories with categorical tracks");
                var style=new JsonObject();style.add("category",json(WashuCli.file(opts,"categories")));config.add("options",style);
            }
            return new Selection(List.of(new Track(field(name),type,f,map,"blue","red",config)),List.of());
        }
        if (opts.containsKey("categories") || opts.containsKey("name") || opts.containsKey("type")) throw new IOException("Put track names and options.category in the hub");
        Path hub=WashuCli.file(opts,"tracks");
        Path root=opts.containsKey("track-root") ? Path.of(opts.get("track-root")).toAbsolutePath().normalize() : hub.getParent();
        if (!Files.isDirectory(root)) throw new NoSuchFileException("--track-root "+root);
        var tracks=new ArrayList<Track>(); var sources=new HashMap<Path,String>();
        var ignored=new TreeSet<String>();
        JsonElement entries=json(hub);
        if (!entries.isJsonArray()) throw new IOException("Expected a WashU data hub JSON array");
        for (JsonElement entry:entries.getAsJsonArray()) {
            if (!entry.isJsonObject()) throw new IOException("Expected a track object in the data hub");
            JsonObject t=entry.getAsJsonObject();
            String type=string(t,"type","").toLowerCase(Locale.ROOT);
            String filename=string(t,"filename",null), url=string(t,"url",null);
            String name=string(t,"name",filename!=null ? filename : url);
            if (opts.containsKey("track") && !opts.get("track").equals(name)) continue;
            if (!Set.of("categorical","bed").contains(type) && !(preparation && type.equals("longrange"))) { ignored.add(type); continue; }
            String assembly=string(t,"genome",null);
            if (assembly!=null && !WashuRegion.genome(assembly).equals(genome))
                throw new IOException("Track "+name+" declares genome "+assembly+" but the query uses "+genome+". Supply coordinates and tracks in one assembly");
            if (filename==null && url==null) throw new IOException("Supply filename or url for track "+name);
            String origin=filename!=null ? filename : url;
            Path p=local(root,origin);
            String previous=sources.putIfAbsent(p,origin);
            if (previous!=null && !previous.equals(origin)) throw new IOException("Two hub sources resolve to "+p+". Supply distinct local filenames");
            if (!Files.isRegularFile(p)) throw new NoSuchFileException("Track "+name+" requires "+p+" (source "+origin+"). Restore this track under --track-root or provide a local filename in the hub");
            JsonObject options=t.has("options") ? t.getAsJsonObject("options") : new JsonObject();
            tracks.add(new Track(field(name),type,p,options.has("category") ? categories(options.getAsJsonObject("category")) : Map.of(),
                field(string(options,"color","blue")),field(string(options,"color2","red")),t));
        }
        if (tracks.isEmpty()) throw new IOException("No matching categorical or BED tracks in the hub. Check --track and the hub track types");
        return new Selection(List.copyOf(tracks),ignored.isEmpty() ? List.of() : List.of("Skipped hub track types outside this operation: "+String.join(", ",ignored)));
    }

    private static Path local(Path root,String location) throws IOException {
        if (location.startsWith("https://") || location.startsWith("http://")) {
            URI uri=URI.create(location);
            String path=uri.getPath();
            if (path==null || path.endsWith("/")) throw new IOException("Provide a filename for hub source "+location);
            return root.resolve(Path.of(path).getFileName().toString()).normalize();
        }
        Path p=Path.of(location);
        return p.isAbsolute() ? p.normalize() : root.resolve(p).normalize();
    }

    private static JsonElement json(Path file) throws IOException {
        try (var in=Files.newBufferedReader(file)) { return JsonParser.parseReader(in); }
    }

    private static Map<String,Category> categories(JsonObject entries) throws IOException {
        var result=new LinkedHashMap<String,Category>();
        for (var e:entries.entrySet()) {
            if (!e.getValue().isJsonObject()) throw new IOException("Expected a category object for "+e.getKey());
            JsonObject c=e.getValue().getAsJsonObject();
            result.put(field(e.getKey()),new Category(field(string(c,"name",e.getKey())),field(string(c,"color","blue"))));
        }
        return Collections.unmodifiableMap(result);
    }

    private static String string(JsonObject object,String key,String fallback) {
        return object.has(key) && !object.get(key).isJsonNull() ? object.get(key).getAsString() : fallback;
    }

    static String field(String s) throws IOException {
        if (s==null || s.indexOf('\t')>=0 || s.indexOf('\r')>=0 || s.indexOf('\n')>=0 || s.indexOf('\0')>=0)
            throw new IOException("Missing track/feature identifier or a control character in a tabular field");
        return s;
    }
}