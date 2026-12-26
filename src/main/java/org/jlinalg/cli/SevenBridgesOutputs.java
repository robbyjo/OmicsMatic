/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Check task-detail references against independent expectations before releasing an inventory. */
final class SevenBridgesOutputs {
    private SevenBridgesOutputs() {}

    private static final Pattern PROJECT = Pattern.compile(RheoInputTypes.ID + "/" + RheoInputTypes.ID);
    private static final Pattern APP = Pattern.compile(PROJECT + "/" + RheoInputTypes.ID + "/(?:0|[1-9][0-9]*)");
    private static final String REQUEST = "Supply only project, versioned app, lowercase task UUID and nonempty ports.";
    private static final String CONTRACT = "Check port names and types. File[] requires a positive integer count. "
            + "Use secondary for the exact number of companions per file, default zero.";
    private static final String FILE = "Check File classes, platform path IDs and secondaryFiles arrays. "
            + "Use distinct IDs within each requested port and no nested companion files.";
    private static final String DETAIL = "Use full task details with the expected ID, project and exact app revision.";
    private static final String HOLD = "Hold results. Require a COMPLETED regular task without errors. "
            + "Check task details and logs before proceeding.";

    record Port(String name, boolean array, int count, int secondary) {}
    record Request(String project, String app, String task, List<Port> ports) {}

    private static void require(boolean condition, String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }

    private static Map<?,?> object(Object value, String message) {
        if (value instanceof Map<?,?> map) return map;
        throw new IllegalArgumentException(message);
    }

    private static String identifier(Object value, Pattern pattern, String message) {
        if (value instanceof String id && pattern.matcher(id).matches()) return id;
        throw new IllegalArgumentException(message);
    }

    private static int count(Object value, int min) {
        if (value instanceof Long n && n >= min && n <= Integer.MAX_VALUE) return n.intValue();
        throw new IllegalArgumentException(CONTRACT);
    }

    static Request request(Map<String,String> opts, Map<String,Object> manifest) throws Exception {
        var proof = new HashMap<String,Object>();
        var spec = object(SevenBridgesValidation.readJson(opts, "input", proof), REQUEST);
        // Hash the same bytes we parsed. The bridge checks this digest again before any API call.
        manifest.put("input_sha256", Map.of("input", proof.get("input_sha256")));
        require(Set.of("project","app","task","ports").equals(spec.keySet()), REQUEST);
        var ports = new ArrayList<Port>();
        for (var entry : object(spec.get("ports"), REQUEST).entrySet()) {
            String name = identifier(entry.getKey(), RheoInputTypes.ID, CONTRACT);
            var port = object(entry.getValue(), CONTRACT);
            boolean array = "File[]".equals(port.get("type"));
            require(name.length() <= 256 && (array || "File".equals(port.get("type")))
                    && Set.of("type","count","secondary").containsAll(port.keySet())
                    && array == port.containsKey("count"), CONTRACT);
            ports.add(new Port(name, array, array ? count(port.get("count"), 1) : 1,
                    port.containsKey("secondary") ? count(port.get("secondary"), 0) : 0));
        }
        require(!ports.isEmpty(), REQUEST);
        return new Request(identifier(spec.get("project"), PROJECT, REQUEST),
                identifier(spec.get("app"), APP, REQUEST),
                identifier(spec.get("task"), SevenBridgesRheo.ID, REQUEST), List.copyOf(ports));
    }

    private static List<?> row(Writer table, Port port, int index, int companion, Object value, Set<String> ids)
            throws IOException {
        var file = object(value, FILE);
        String id = identifier(file.get("path"), RheoInputTypes.ID, FILE);
        require("File".equals(file.get("class")) && ids.add(id), FILE);
        Object links = file.containsKey("secondaryFiles") ? file.get("secondaryFiles") : List.of();
        require(links instanceof List<?>, FILE);
        var linked = (List<?>) links;
        require(linked.size() == (companion == 0 ? port.secondary() : 0),
                "Hold results. Check secondaryFiles counts per primary and remove nested links.");
        table.write(port.name() + "\t" + index + (companion == 0 ? "\tPRIMARY\t" : "\tSECONDARY\t")
                + companion + "\tFile\t" + id + "\n");
        return linked;
    }

    static void writeProjection(Request request, String reply, Path dir, List<String> warnings) throws IOException {
        var detail = object(SimpleJson.parse(reply), DETAIL);
        require(detail.get("ignored") instanceof Long n && n >= 0, DETAIL);
        ignored((long) detail.get("ignored"), warnings);
        write(request, detail, dir, warnings);
    }

    private static void ignored(long extra, List<String> warnings) {
        if (extra > 0) warnings.add("WARNING. Ignored " + extra + " unrequested output ports. Review the deployment schema.");
    }

    static void write(Request request, Object detail, Path dir, List<String> warnings) throws IOException {
        var task = object(detail, DETAIL);
        require(request.project().equals(task.get("project")) && request.app().equals(task.get("app"))
                && request.task().equals(task.get("id")), DETAIL);
        Object errors = task.get("errors");
        require("COMPLETED".equals(task.get("status"))
                && (!task.containsKey("batch") || Boolean.FALSE.equals(task.get("batch")))
                && (errors == null || Map.of().equals(errors) || List.of().equals(errors)), HOLD);
        var outputs = object(task.get("outputs"), "Fetch task details with the outputs object included.");
        try (var table = Files.newBufferedWriter(dir.resolve("outputs.tsv"))) {
            table.write("port\tindex\trole\tsecondary_index\tclass\tfile_id\n");
            int ordinal = 0;
            for (Port port : request.ports()) {
                ordinal++;
                Object value = outputs.get(port.name());
                String message = "Hold results. Check requested port " + ordinal + " for a missing or null value, "
                        + "wrong File shape or incorrect array length.";
                require(value != null && port.array() == (value instanceof List<?>), message);
                var values = value instanceof List<?> list ? list : List.of(value);
                require(values.size() == port.count(), message);
                var ids = new HashSet<String>();
                int i = 0;
                for (Object item : values) {
                    var links = row(table, port, ++i, 0, item, ids);
                    int j = 0;
                    for (Object link : links) row(table, port, i, ++j, link, ids);
                }
            }
        }
        ignored(outputs.size() - request.ports().size(), warnings);
        warnings.add("WARNING. File references only. Keep outputs.tsv private. Verify permissions, sample identity, "
                + "file contents and checksums separately. No files downloaded.");
    }
}
