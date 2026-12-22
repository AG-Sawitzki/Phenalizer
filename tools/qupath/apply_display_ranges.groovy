/**
 * Apply channel display ranges (<unique_region>.display.json from tools/display_ranges.py) and channel colours
 * (channel_colors_rgb_hex in the sidecar <unique_region>.json, written by tools/region_to_ome.py from the project's
 * channel_colors.csv) to the images of a QuPath project (QuPath 0.7.0). Display only: pixel values and annotations
 * are not changed. Use it after the OME-TIFFs were converted again with a new colour table: a project keeps the
 * colours it stored when the image was added, so new image files alone don't change them.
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
import qupath.lib.common.ColorTools
import qupath.lib.scripting.QP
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
    // colours: from the sidecar, by position, only if its channel names are the image's
    def colNote = ''
    def side = new File(imgFile.getParentFile(), region + '.json')
    if (side.isFile()) {
        def sj = JsonParser.parseString(side.getText('UTF-8')).getAsJsonObject()
        def hex = sj.getAsJsonArray('channel_colors_rgb_hex')
        def sideNames = sj.getAsJsonArray('channels')
        def serverNames = imageData.getServer().getMetadata().getChannels().collect { it.getName() }
        if (hex != null && sideNames != null && hex.size() == serverNames.size()
                && (0..<sideNames.size()).every { sideNames.get(it).getAsString() == serverNames[it] }) {
            def cols = (0..<hex.size()).collect { i ->
                def h = hex.get(i).getAsString().replace('#', '')
                ColorTools.packRGB(Integer.parseInt(h[0..1], 16), Integer.parseInt(h[2..3], 16), Integer.parseInt(h[4..5], 16))
            } as Integer[]
            QP.setChannelColors(imageData, cols)
            imageData.removeProperty(ImageDisplay.class.getName())   // the stored display held the old colours
            colNote = ', colours from ' + side.getName()
        } else {
            println "  WARNING ${region}: ${side.getName()} has no matching channel colours; colours left as they are"
        }
    }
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
            "${ranges.get(0).getAsJsonObject().get('min').getAsFloat()}-${ranges.get(0).getAsJsonObject().get('max').getAsFloat()})${colNote}"
    done++
}
project.syncChanges()
println "Done: ${done} images set, ${skipped} skipped"
