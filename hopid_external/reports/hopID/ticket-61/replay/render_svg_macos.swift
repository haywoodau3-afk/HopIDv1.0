import AppKit
import Foundation
let url = URL(fileURLWithPath: CommandLine.arguments[1])
guard let image = NSImage(contentsOf: url) else { fputs("NSImage could not read SVG\n", stderr); exit(1) }
image.size = NSSize(width: 2300, height: 1510)
guard let cg = image.cgImage(forProposedRect: nil, context: nil, hints: nil) else { fputs("No CGImage representation\n", stderr); exit(2) }
let bitmap = NSBitmapImageRep(cgImage: cg)
guard let png = bitmap.representation(using: .png, properties: [:]) else { fputs("PNG encode failed\n", stderr); exit(3) }
try png.write(to: URL(fileURLWithPath: CommandLine.arguments[2]))
print("rendered \(cg.width)x\(cg.height)")
