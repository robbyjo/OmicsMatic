/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/** Only the validated identifiers, status and optional state fingerprint leave the bridge. */
final class SevenBridgesRheo {
    private SevenBridgesRheo() {}

    static final Pattern ID = Pattern.compile("[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}");
    static final Pattern VERSION = Pattern.compile("[A-Za-z0-9][A-Za-z0-9._+-]{0,127}");
    private static final Pattern SHA256 = Pattern.compile("[0-9a-f]{64}");
    private static final Set<String> ACTIONS = Set.of("rheo-check","rheo-run","rheo-status","rheo-state");
    private static final Set<String> STATES = Set.of("CREATED","RUNNING","ABORTED","FINISHED","FAILED",
            "QUEUED_FOR_EXECUTION","SENT_TO_EXECUTION","QUEUED_FOR_TERMINATION");

    static void write(String action, String reply, Path dir, List<String> warnings) throws IOException {
        boolean partialRun = "rheo-run".equals(action) && reply != null && reply.endsWith("\tPARTIAL");
        if (partialRun) reply = reply.substring(0, reply.length() - "\tPARTIAL".length());
        String[] fields = reply == null ? new String[0] : reply.split("\t", -1);
        boolean check = "rheo-check".equals(action);
        if (fields.length != 7 || !fields[0].equals(action) || !ACTIONS.contains(action)
                || !ID.matcher(fields[1]).matches() || !ID.matcher(fields[2]).matches()
                || !VERSION.matcher(fields[3]).matches()
                || (check ? !fields[4].equals("-") || !Set.of("READY", "PARTIAL").contains(fields[5])
                          : !ID.matcher(fields[4]).matches() || !STATES.contains(fields[5]))
                || (action.equals("rheo-state") ? !SHA256.matcher(fields[6]).matches() : !fields[6].equals("-")))
            throw new IOException("Unexpected RHEO response. Check platform status before retrying.");

        Files.writeString(dir.resolve("automation.tsv"),
                "action\tautomation\tpackage\tversion\trun\tstatus\tstate_sha256\n" + reply + "\n",
                StandardOpenOption.CREATE_NEW);

        String status = fields[5];
        if (partialRun) warnings.add("PARTIAL. The run was submitted with unchecked input types. "
                + "Verify custom inputs and defaults on the platform. Do not submit the run again.");
        switch (status) {
            case "PARTIAL" -> warnings.add("PARTIAL. No automation run was requested. Check unsupported input "
                    + "types and defaults against the deployment before submission. Run rheo-validate locally.");
            case "FAILED", "ABORTED" -> warnings.add("RHEO RUN " + status
                    + ". Review platform logs and charges before retrying. Do not use incomplete outputs.");
            case "READY" -> warnings.add("Package check only. No automation run was requested. Check complex types and permissions separately.");
            case "FINISHED" -> warnings.add("RHEO RUN FINISHED. Check the workflow outputs before using them.");
            default -> warnings.add("RHEO RUN " + status + ". TRANSITION IN PROGRESS. "
                    + "Use rheo-status to check this run later. Do not repeat the run request.");
        }
        warnings.add("Command completion confirms the API response only. Results and charges are unverified. "
                + "Check both on the platform and keep automation.tsv private.");
    }
}
