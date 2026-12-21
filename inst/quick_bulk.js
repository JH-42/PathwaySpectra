ObjC.import('AppKit')

function run(argv) {
  const raw = $.NSString.stringWithContentsOfFileEncodingError(argv[0], $.NSUTF8StringEncoding, null)
  const fields = ObjC.unwrap(raw).replace(/\r?\n$/, '').split('\n').map(decodeURIComponent)
  const kind = fields[0], title = fields[1], args = fields.slice(4)
  const app = $.NSApplication.sharedApplication
  app.setActivationPolicy($.NSApplicationActivationPolicyAccessory)
  app.activateIgnoringOtherApps(true)
  const ok = value => 'ok:' + encodeURIComponent(value)
  if (kind === 'file') {
    const panel = $.NSOpenPanel.openPanel
    panel.message = title
    return panel.runModal === $.NSModalResponseOK ? ok(ObjC.unwrap(panel.URL.path)) : 'cancel'
  }

  const alert = $.NSAlert.alloc.init
  alert.messageText = title
  alert.addButtonWithTitle(fields[2])
  alert.addButtonWithTitle(fields[3]).keyEquivalent = '\x1b'
  let result
  if (kind === 'input') {
    const input = $.NSTextField.alloc.initWithFrame($.NSMakeRect(0, 0, 420, 26))
    input.stringValue = args[0] || ''
    alert.informativeText = args[1] || ''
    alert.accessoryView = input
    alert.window.initialFirstResponder = input
    result = () => ObjC.unwrap(input.stringValue)
  } else if (kind === 'confirm') {
    alert.informativeText = args[0]
    result = () => 'yes'
  } else if (kind === 'choice') {
    const menu = $.NSPopUpButton.alloc.initWithFramePullsDown($.NSMakeRect(0, 0, 440, 28), false)
    menu.addItemWithTitle('—')
    const required = args.pop()
    const labels = args.slice(1)
    labels.forEach((label, index) => menu.addItemWithTitle(String(index + 1)))
    labels.forEach((label, index) => { menu.itemAtIndex(index + 1).title = label })
    menu.selectItemAtIndex(Number(args[0]))
    alert.accessoryView = menu
    result = () => {
      if (menu.indexOfSelectedItem > 0) return menu.indexOfSelectedItem
      alert.informativeText = required
      return null
    }
  } else if (kind === 'checks') {
    const count = Number(args[1]), defaults = args[2], locked = args[3]
    const reset = args[7], labels = args.slice(8)
    const height = labels.length * 26
    const scroll = $.NSScrollView.alloc.initWithFrame($.NSMakeRect(0, 0, 470, Math.min(320, height + 18)))
    scroll.hasVerticalScroller = true
    scroll.hasHorizontalScroller = true
    scroll.autohidesScrollers = true
    const view = $.NSView.alloc.initWithFrame($.NSMakeRect(0, 0, 450, height))
    let width = 450
    const boxes = labels.map((label, index) => {
      const box = $.NSButton.alloc.initWithFrame($.NSMakeRect(0, height - 26 * (index + 1), 440, 24))
      box.setButtonType($.NSSwitchButton)
      box.title = label
      box.sizeToFit
      width = Math.max(width, box.frame.size.width + 10)
      box.state = Number(defaults[index])
      box.enabled = locked[index] !== '1'
      view.addSubview(box)
      return box
    })
    view.setFrameSize($.NSMakeSize(width, height))
    scroll.documentView = view
    scroll.contentView.scrollToPoint($.NSMakePoint(0, Math.max(0, height - scroll.contentSize.height)))
    alert.accessoryView = scroll
    alert.informativeText = args[0]
    alert.addButtonWithTitle(args[4])
    alert.addButtonWithTitle(args[5])
    result = button => {
      if (button === 2 || button === 3) {
        for (let index = 0; index < count; index++) {
          boxes[index].state = button === 2 ? 1 : Number(reset[index])
        }
        return null
      }
      const bits = boxes.map(box => box.state).join('')
      if (bits.slice(0, count).includes('1')) return bits
      alert.informativeText = args[6] + '\n' + args[0]
      return null
    }
  } else throw Error('Unknown dialog')

  while (true) {
    const button = alert.runModal - $.NSAlertFirstButtonReturn
    if (![0, 2, 3].includes(button)) return 'cancel'
    const value = result(button)
    if (value !== null) return ok(value)
  }
}
