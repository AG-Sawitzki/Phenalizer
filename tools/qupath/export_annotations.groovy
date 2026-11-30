/**
 * Export all annotations of every image in a QuPath project as GeoJSON, one file per region (QuPath 0.7.0).
 *
 * Output: <project folder>/annotations_geojson/<unique_region>.geojson (FeatureCollection) and
 *         <project folder>/annotations_geojson/export_summary.csv (one row per image).
 * Coordinates are full-resolution pixels of the region image (= cell x/y of that region).
 * Slide (qptiff) coordinates: slide_x = x + offset_px.x, slide_y = y + offset_px.y (stored in the file).
 *
 * Every feature has, besides QuPath's own properties:
 *   class: "<layer>:<label>" (e.g. "integrity:piece_01", "architecture:lumen"), layer, label,
 *   unique_region. Annotations without a class, or with a class that is not "<layer>: <label>",
 *   are exported too and listed as warnings.
 *
 * GUI: open the project, Automate > Script editor, open this file, Run (not "Run for project").
 *      The image that is open is exported with its current (also unsaved) annotations; the others
 *      as last saved.
 * Command line:
 *   "QuPath-0.7.0 (console).exe" script export_annotations.groovy -a "D:\topgut\qupath\<slide>\project.qpproj"
 */
import com.google.gson.JsonArray
import com.google.gson.JsonObject
import com.google.gson.JsonParser
import com.google.gson.JsonPrimitive
import java.awt.image.BufferedImage
import java.time.LocalDateTime
import java.time.format.DateTimeFormatter
import qupath.lib.common.GeneralTools
import qupath.lib.io.GsonTools
import qupath.lib.projects.ProjectIO

def a = binding.hasVariable('args') ? (args as List) : []
def project = a ? ProjectIO.loadProject(new File(a[0]), BufferedImage) : getProject()
if (project == null)
    throw new IllegalStateException('Open a project first (or pass the .qpproj path with -a)')
def projDir = project.getPath().getParent().toFile()
def outDir = new File(projDir, 'annotations_geojson')
outDir.mkdirs()

def current = a ? null : getCurrentImageData()
def currentEntry = current == null ? null : project.getEntry(current)
def gson = GsonTools.getInstance(true)
def stamp = LocalDateTime.now().format(DateTimeFormatter.ISO_LOCAL_DATE_TIME)
def known = project.getPathClasses().collect { it.toString() } as Set
def summary = ['unique_region,n_annotations,n_unclassified,classes,warnings,file']
int nWarn = 0

project.getImageList().each { entry ->
    def region = entry.getImageName()
    def useCurrent = currentEntry != null && entry == currentEntry
    def hierarchy = useCurrent ? current.getHierarchy() : entry.readHierarchy()
    def annotations = hierarchy.getAnnotationObjects()
    def warnings = []
    def features = new JsonArray()
    def classCounts = new TreeMap<String, Integer>()
    annotations.each { obj ->
        def f = JsonParser.parseString(gson.toJson(obj)).getAsJsonObject()  // toJsonTree is not supported for PathObjects
        def props = f.has('properties') ? f.getAsJsonObject('properties') : new JsonObject()
        def pc = obj.getPathClass()
        String cls = null
        if (pc == null) {
            warnings << 'unclassified annotation'
        } else {
            def parts = pc.toString().split(':').collect { it.trim() }
            cls = parts.join(':')
            if (parts.size() != 2) warnings << "class '${pc}' is not <layer>: <label>"
            else {
                props.add('layer', new JsonPrimitive(parts[0]))
                props.add('label', new JsonPrimitive(parts[1]))
            }
            if (!(pc.toString() in known)) warnings << "class '${pc}' is not in the project's class list"
        }
        props.add('class', cls == null ? null : new JsonPrimitive(cls))
        props.add('unique_region', new JsonPrimitive(region))
        f.add('properties', props)
        features.add(f)
        classCounts.merge(cls ?: '(none)', 1, Integer::sum)
    }
    warnings = warnings.unique()

    def fc = new JsonObject()
    fc.addProperty('type', 'FeatureCollection')
    fc.addProperty('unique_region', region)
    def md = entry.getMetadata()
    fc.addProperty('slide', md.get('slide') as String)      // null for images not added by create_projects.groovy
    if (md.get('offset_x_px') != null) {
        def off = new JsonObject()
        off.addProperty('x', md.get('offset_x_px') as long)
        off.addProperty('y', md.get('offset_y_px') as long)
        fc.add('offset_px', off)
    }
    fc.addProperty('coordinates', 'full-resolution pixels of the region image; slide = region + offset_px')
    fc.addProperty('qupath_version', GeneralTools.getVersion())
    fc.addProperty('exported', stamp)
    fc.addProperty('source', useCurrent ? 'open image (current annotations)' : 'saved image data')
    fc.add('features', features)
    def out = new File(outDir, region + '.geojson')
    out.setText(gson.toJson(fc), 'UTF-8')

    def cc = classCounts.collect { k, v -> "${k}=${v}" }.join(' ')
    summary << [region, annotations.size(), classCounts.getOrDefault('(none)', 0), "\"${cc}\"",
                "\"${warnings.join('; ')}\"", out.getName()].join(',')
    println "${region}: ${annotations.size()} annotations ${cc}" + (warnings ? "  WARNING: ${warnings.join('; ')}" : '')
    nWarn += warnings.size()
}
new File(outDir, 'export_summary.csv').setText(summary.join('\n') + '\n', 'UTF-8')
println "Exported ${project.getImageList().size()} images to ${outDir}" + (nWarn ? " (${nWarn} warnings, see above)" : '')
