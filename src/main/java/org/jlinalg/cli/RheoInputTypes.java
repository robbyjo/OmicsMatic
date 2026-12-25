/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/** RHEO input shapes, shared by supplied values and effective defaults. No resource lookups. */
final class RheoInputTypes {
    private RheoInputTypes() {}

    static final Pattern ID = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9._-]*");
    private static final Pattern SLUG = Pattern.compile(ID + "/" + ID);
    private static final Set<String> KNOWN = Set.of("String", "Int", "Float", "Bool", "Boolean",
            "File", "Folder", "Project", "VolumeFile", "VolumeFolder");

    private static boolean volume(String text) {
        int colon = text.indexOf(':');
        if (colon < 0 || !SLUG.matcher(text.substring(0, colon)).matches()) return false;
        String path = text.substring(colon + 1);
        if (path.indexOf('\\') >= 0 || path.codePoints().anyMatch(Character::isISOControl)) return false;
        for (String part : path.split("/", -1)) {
            if (part.codePoints().allMatch(c -> Character.isWhitespace(c) || Character.isSpaceChar(c)) || part.equals(".") || part.equals("..")) return false;
        }
        return true;
    }

    private static boolean valid(String type, Object value) {
        return switch (type) {
            case "String" -> value instanceof String;
            case "Int" -> value instanceof Long;
            case "Boolean", "Bool" -> value instanceof Boolean;
            case "Float" -> value instanceof Number n && Double.isFinite(n.doubleValue());
            case "File", "Folder" -> value instanceof String s && ID.matcher(s).matches();
            case "Project" -> value instanceof String s && SLUG.matcher(s).matches();
            case "VolumeFile", "VolumeFolder" -> value instanceof String s && volume(s);
            default -> throw new IllegalArgumentException("Unknown RHEO input type");
        };
    }

    private static String element(String name) {
        return switch (name) {
            case "str" -> "String";
            case "int" -> "Int";
            case "bool" -> "Bool";
            case "float" -> "Float";
            default -> name;
        };
    }

    /** Return false when a field still needs manual review. Only known type names enter diagnostics. */
    static boolean checked(Object type, Object value, String where, boolean explicit) {
        if (!(type instanceof String kind)) return false;
        String help = explicit ? ". Correct the supplied value." : ". Correct the default or supply an override.";
        if (kind.equals("List") || (kind.startsWith("List[") && kind.endsWith("]"))) {
            if (!(value instanceof List<?> items))
                throw new IllegalArgumentException(where + " expects a JSON array" + help);
            if (kind.equals("List")) return false;
            String itemType = element(kind.substring(5, kind.length() - 1));
            if (!KNOWN.contains(itemType)) return false;
            int index = 0;
            for (Object item : items) {
                index++;
                if (!valid(itemType, item))
                    throw new IllegalArgumentException(where + ", item " + index + " expects " + itemType + help);
            }
            return true;
        }
        if (!KNOWN.contains(kind)) return false;
        if (!valid(kind, value)) throw new IllegalArgumentException(where + " expects " + kind + help);
        return true;
    }
}
