/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** Named is_a hierarchy in a versioned EFO OBO export. No OWL reasoning or synonym expansion. */
final class UkbEfo {
    private static final Pattern ID = Pattern.compile("([A-Za-z][A-Za-z0-9.-]*)[:_]([A-Za-z0-9][A-Za-z0-9._-]*)");
    // The full release includes imported geographic resources alongside EFO and OBO identifiers.
    private static final Pattern DBPEDIA = Pattern.compile("https?://dbpedia\\.org/resource/[A-Za-z0-9._-]+");
    private static final Pattern PURL = Pattern.compile("https?://purl\\.obolibrary\\.org/obo/([^/]+)");
    private static final Pattern EBI = Pattern.compile("https?://(?:www\\.)?ebi\\.ac\\.uk/efo/(EFO[_:][0-9]+)");
    private final String version;
    private final Map<String,Set<String>> children;
    private final int edges;

    private UkbEfo(String version, Map<String,Set<String>> children, int edges) {
        this.version=version;
        this.children=children;
        this.edges=edges;
    }

    String version() { return version; }
    int liveTerms() { return children.size(); }
    int edges() { return edges; }
    boolean live(String term) { return children.containsKey(term); }

    static String normalize(String raw) throws IOException {
        if (raw==null || raw.isBlank() || !raw.equals(raw.strip()))
            throw new IOException("Supply one EFO or imported term identifier per field");
        if (DBPEDIA.matcher(raw).matches()) return raw;
        var purl=PURL.matcher(raw);
        var ebi=EBI.matcher(raw);
        String value=purl.matches() ? purl.group(1) : ebi.matches() ? ebi.group(1) : raw;
        var id=ID.matcher(value);
        if (!id.matches() || id.group(1).equals("EFO") && !id.group(2).matches("[0-9]+"))
            throw new IOException("Expected a compact term ID, EBI EFO URI or OBO PURL");
        // Case and leading zeros are significant, including for imports such as NCBITaxon.
        return id.group(1)+":"+id.group(2);
    }

    private static final class Term {
        String id;
        Boolean obsolete;
        final Set<String> parents=new LinkedHashSet<>();

        boolean live() { return !Boolean.TRUE.equals(obsolete); }

        void finish(Map<String,Term> terms) throws IOException {
            if (id==null) throw new IOException("Missing id in [Term] stanza");
            if (terms.putIfAbsent(id,this)!=null) throw new IOException("Duplicate EFO ontology term "+id);
        }
    }

    // EFO emits is_a: ID {source="..."} ! label. Qualifiers and comments do not name extra parents.
    private static String target(String value) throws IOException {
        int i=0;
        while (i<value.length() && !Character.isWhitespace(value.charAt(i))) i++;
        String rest=value.substring(i).stripLeading();
        if (!rest.isEmpty() && !rest.startsWith("!") && !(rest.startsWith("{") && rest.contains("}")))
            throw new IOException("Unexpected text after OBO term identifier");
        return normalize(value.substring(0,i));
    }

    static UkbEfo load(Path file) throws IOException {
        var terms=new LinkedHashMap<String,Term>();
        String version=null;
        boolean header=true;
        Term current=null;
        try (var reader=FollowupSupport.textReader(file)) {
            String line;
            int n=0;
            while ((line=reader.readLine())!=null) {
                n++;
                if (n==1 && line.startsWith("\uFEFF")) line=line.substring(1);
                line=line.strip();
                if (line.isEmpty() || line.startsWith("!")) continue;
                if (line.startsWith("[")) {
                    if (current!=null) current.finish(terms);
                    header=false;
                    current=switch (line) {
                        case "[Term]" -> new Term();
                        case "[Typedef]", "[Instance]" -> null;
                        default -> throw new IOException("Unknown OBO stanza at line "+n);
                    };
                    continue;
                }
                int split=line.indexOf(':');
                if (split<1) throw new IOException("Malformed OBO tag at line "+n);
                String tag=line.substring(0,split);
                if (header) {
                    if (tag.equals("data-version")) {
                        version=readVersion(line,split,version);
                    } else if (tag.equals("id") || tag.equals("is_a") || tag.equals("is_obsolete")) {
                        throw new IOException("Missing [Term] stanza before line "+n);
                    }
                    continue;
                }
                if (current==null) continue;
                switch (tag) {
                    case "id" -> {
                        if (current.id!=null) throw new IOException("Repeated term id tag at line "+n);
                        current.id=target(line.substring(split+1).strip());
                    }
                    case "is_a" -> current.parents.add(target(line.substring(split+1).strip()));
                    case "is_obsolete" -> {
                        if (current.obsolete!=null) throw new IOException("Repeated is_obsolete at line "+n);
                        current.obsolete=switch (line.substring(split+1).split("!",2)[0].strip()) {
                            case "true" -> true;
                            case "false" -> false;
                            default -> throw new IOException("Invalid is_obsolete at line "+n);
                        };
                    }
                    default -> { /* alt_id, relationship, and intersection_of are not parent assertions. */ }
                }
            }
        }
        if (current!=null) current.finish(terms);
        if (version==null) throw new IOException("Supply a versioned EFO OBO file with a data-version header");
        return graph(version,terms);
    }

    private static String readVersion(String line,int split,String previous) throws IOException {
        String version=line.substring(split+1).strip();
        if (previous!=null || version.isEmpty() || version.indexOf('\uFFFD')>=0
                || version.chars().anyMatch(Character::isISOControl))
            throw new IOException("Expected one nonempty OBO data-version");
        return version;
    }

    private static UkbEfo graph(String version, Map<String,Term> terms) throws IOException {
        var children=new LinkedHashMap<String,Set<String>>();
        var pending=new HashMap<String,Integer>();
        var queue=new ArrayDeque<String>();
        int edges=0;
        for (Term t:terms.values()) {
            if (!t.live()) continue;
            children.put(t.id,new LinkedHashSet<>());
            pending.put(t.id,t.parents.size());
            if (t.parents.isEmpty()) queue.add(t.id);
        }
        if (children.isEmpty()) throw new IOException("No live terms in EFO ontology");
        for (Term t:terms.values()) {
            if (!t.live()) continue;
            for (String parent:t.parents) {
                var next=children.get(parent);
                if (next==null) throw new IOException("Unknown or obsolete parent "+parent+" of "+t.id);
                next.add(t.id);
                edges++;
            }
        }
        // Check every component, including cycles unreachable from any root. No recursion on long chains.
        int visited=0;
        while (!queue.isEmpty()) {
            visited++;
            for (String child:children.get(queue.remove()))
                if (pending.merge(child,-1,Integer::sum)==0) queue.add(child);
        }
        if (visited!=children.size()) throw new IOException("Cycle in named EFO is_a edges");
        return new UkbEfo(version,children,edges);
    }

    Map<String,Integer> descendants(String root) throws IOException {
        root=normalize(root);
        if (!live(root)) throw new IOException("Unknown or obsolete mapped term "+root+" in "+version);
        var result=new LinkedHashMap<String,Integer>();
        var queue=new ArrayDeque<String>();
        result.put(root,0);
        queue.add(root);
        while (!queue.isEmpty()) {
            String parent=queue.remove();
            int depth=result.get(parent)+1;
            for (String child:children.get(parent))
                if (result.putIfAbsent(child,depth)==null) queue.add(child);
        }
        return Collections.unmodifiableMap(result);
    }
}
