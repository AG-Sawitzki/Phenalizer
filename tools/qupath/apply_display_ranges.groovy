/**
 * Apply channel display ranges (<unique_region>.display.json from tools/display_ranges.py) to the images of a
 * QuPath project (QuPath 0.7.0). Display only: pixel values and annotations are not changed.
 *
 * The .display.json is looked for next to each image file (the OME-TIFF). Channels are matched by position and
 * checked by name; an image whose names do not match is skipped with a warning. Close the project in QuPath
 * before running this from the command line (otherwise QuPath may save the old display again).
 *
 * GUI: open the project, Automate > Script editor, open this file, Run.
 * Command line:
 *   "QuPath-0.7.0 (console).exe" script apply_display_ranges.groovy -a "D:\topgut\qupath\<slide>\project.qpproj"
 */
import com.google.gson.JsonParser
import java.awt.image.BufferedImage
import qupath.lib.display.ImageDisplay
import qupath.lib.projects.ProjectIO

def a = binding.hasVariable('args') ? (args as List) : []
def project = a ? ProjectIO.loadProject(new File(a[0]), BufferedImage) : getProject()
if (project == null)
    throw new IllegalStateException('Open a project first (or pass the .qpproj path with -a)')

int done = 0, skipped = 0
project.getImageList().each { entry ->
    def region = entry.getImageName()
    def uris = entry.getURIs()
    def imgFile = uris ? new File(uris[0]) : null
    def disp = imgFile == null ? null : new File(imgFile.getParentFile(), region + '.display.json')
    if (disp == null || !disp.isFile()) {
        println "  ${region}: no ${region}.display.json next to the image, skipped"
        skipped++
        return
    }
    def ranges = JsonParser.parseString(disp.getText('UTF-8')).getAsJsonObject().getAsJsonArray('channels')
    def imageData = entry.readImageData()
    def display = ImageDisplay.create(imageData)
    def channels = display.availableChannels()
    if (channels.size() != ranges.size()) {
        println "  WARNING ${region}: ${channels.size()} channels in the image, ${ranges.size()} in ${disp.getName()}; skipped"
        skipped++
        imageData.getServer().close()
        return
    }
    def bad = []
    channels.eachWithIndex { ch, i ->
        def r = ranges.get(i).getAsJsonObject()
        def want = r.get('name').getAsString()
        def have = ch.getName().replaceAll(/ \(C\d+\)$/, '')
        if (have != want) bad << "${i}: ${have} != ${want}"
    }
    if (bad) {
        println "  WARNING ${region}: channel names differ (${bad.take(3).join('; ')}); skipped"
        skipped++
        imageData.getServer().close()
        return
    }
    channels.eachWithIndex { ch, i ->
        def r = ranges.get(i).getAsJsonObject()
        display.setMinMaxDisplay(ch, r.get('min').getAsFloat(), r.get('max').getAsFloat())
    }
    imageData.setProperty(ImageDisplay.class.getName(), display.toJSON(false))
    entry.saveImageData(imageData)
    imageData.getServer().close()
    println "  ${region}: display ranges set for ${channels.size()} channels (${ranges.get(0).getAsJsonObject().get('name').getAsString()} " +
            "${ranges.get(0).getAsJsonObject().get('min').getAsFloat()}-${ranges.get(0).getAsJsonObject().get('max').getAsFloat()})"
    done++
}
project.syncChanges()
println "Done: ${done} images set, ${skipped} skipped"
