# Bonito owns the view tree. M01 owns transport and session authorization.
const D = Bonito.DOM
const TITLES = ("Choose a practice dataset", "Check your sample", "Explore reconstruction methods",
                "Compare the approaches", "Review your practice session")
const HINTS = (
    "Start with parallel lines, or try a radial example with a missing detail to fix.",
    "Before making an image, check how the scanner collected the signal.",
    "Choose a method to learn what it needs. This exercise does not compute an image.",
    "Compare the inputs each method needs. No image quality measurements are available.",
    "In a real workflow you could save settings or an image here. This practice session stays in memory.",
)
const TIPS = (
    ("What is sampling?", "The scanner measures signals at many positions in a space called k-space. The pattern of positions determines how we build an image."),
    ("Why check first?", "The position of each sample matters. A wrong position can distort the image even if the reconstruction finishes."),
    ("Which method first?", "Start with RSS for a quick baseline. A sensitivity map describes which parts of the object each receiver coil picks up best."),
    ("What makes a fair comparison?", "Keep the same input, slice and display range. Change one setting at a time."),
    ("What should I save?", "Record the source, sampling pattern, method and settings so you can repeat the work. Keep real scans and images private."),
)

action_button(action, label; class="primary") =
    D.button(label; type="button", class, var"data-action"=action)

function step_button(g, i)
    active = i == g.step
    locked = i > g.reached
    complete = i < g.reached || g.finished
    state = active ? "Current" : locked ? "Locked" : complete ? "Complete" : "Available"
    badge = D.span(complete && !active ? "✓" : string(i); class="number", var"aria-hidden"="true")
    D.button(badge, D.span(STEPS[i], D.small(state)); class="step", type="button",
        var"data-action"="step$i", var"aria-current"=active ? "step" : "false",
        var"aria-disabled"=string(locked))
end

function navigation(g)
    D.nav(D.div("WORKFLOW"; class="eyebrow"),
        [step_button(g,i) for i in eachindex(STEPS)]...,
        D.p("Complete each step to unlock the next."; class="rail-note"),
        action_button("reset","Reset practice"; class="reset");
        var"aria-label"="Practice steps")
end

# These drawings illustrate sample order only. They contain no acquired nodes.
function pattern(radial)
    paths = if radial
        [D.m("path"; d="M50 70 H190", transform="rotate($angle 120 70)") for angle in 0:6:174]
    else
        [D.m("path"; d="M40 $y H200") for y in 14:7:126]
    end
    D.m("svg", D.m("g", paths...; stroke="currentColor", var"stroke-width"="1.25"),
        D.m("circle"; cx=120,cy=70,r=3,fill="white");
        viewBox="0 0 240 140", class="pattern", var"aria-hidden"="true")
end

function source_view(g)
    cards = map(eachindex(SOURCES)) do i
        selected = g.source == i
        D.button(D.span(pattern(i==2), D.span(selected ? "✓" : ""; class="tick",var"aria-hidden"="true");
                        class="diagram"),
                 D.span(D.strong(SOURCES[i].name), D.span(SOURCES[i].sampling),
                        D.small(i==1 ? "Beginner · Recommended" : "Practice fixing a missing path"); class="copy");
                 type="button", class="choice source source$i", var"data-action"="source$i",
                 var"aria-pressed"=string(selected), var"aria-label"=SOURCES[i].name)
    end
    D.div(cards...; class="sources", role="group", var"aria-label"="Practice datasets")
end

function prepare_view(g)
    path = g.source == 1 ? "Known grid" : g.repaired ? "Example coordinates attached" : "Missing coordinates"
    D.div(D.h2("Sampling checklist"), D.p("Grid size and channel count are available."),
          D.p(D.strong("Sample positions · "), path),
          D.p(g.source == 1 ? "Parallel lines fit a regular grid." :
              "Radial data need the path of each spoke. Check whether that information is available.");
          class="note")
end

function method_view(g)
    rows = map(eachindex(METHODS)) do i
        m = METHODS[i]
        D.button(D.strong(m.name), D.span(m.full), D.small(m.reason);
                 type="button", class="choice method", var"data-action"="method$i",
                 var"aria-pressed"=string(g.method==i), var"aria-label"=m.name)
    end
    D.div(rows...; role="group", var"aria-label"="Practice method")
end

function compare_view(g)
    D.div([D.div(D.strong(m.name, g.method == i ? " · Selected" : ""),
                 D.p("Needs ", lowercase(m.need), "."), D.small(m.reason); class="note")
           for (i,m) in enumerate(METHODS)]...)
end

function review_view(g)
    D.div(D.h2(g.finished ? "Practice complete" : "Your choices"),
        D.p(SOURCES[g.source].name, " sampling with ", METHODS[g.method].name, "."),
        D.p("Image and file export are unavailable because this lesson uses sample descriptions only.");
        class="note")
end

function issue_view(g)
    missing = g.issue == :nodes
    D.div(D.h2(missing ? "Sample positions are missing" : "That step is locked"),
          D.p(missing ? "Spoke directions cannot be inferred from timing alone. Attach the example coordinates, then retry the check." :
                        "Finish the current step before jumping ahead."),
          missing ? action_button("repair", "Attach example coordinates"; class="secondary") :
                    action_button("step$(g.step)", "Return to this step"; class="secondary");
          id="issue", role="alert", tabindex="-1")
end

function lesson(g)
    panel = (source_view, prepare_view, method_view, compare_view, review_view)[g.step](g)
    next_label = ("Continue", g.repaired ? "Retry check" : "Check sample",
                  "Compare methods", "Review choices", "Finish practice")[g.step]
    D.section(D.div("STEP $(g.step) OF 5"; class="eyebrow"),
        D.h1(TITLES[g.step]; id="lesson-title", tabindex="-1"), D.p(HINTS[g.step]),
        g.issue == :none ? () : (issue_view(g),), panel,
        D.div(g.step > 1 ? (action_button("back","Back"; class="secondary"),) : (),
              g.finished && g.step == 5 ? action_button("reset","Start again") :
                                         action_button("next", next_label); class="actions");
        class="lesson", var"aria-labelledby"="lesson-title")
end

function context_view(g)
    source = SOURCES[g.source]
    title, tip = TIPS[g.step]
    D.aside(D.div(D.div("SAMPLE DETAILS"; class="eyebrow"),
        D.h2(source.name), D.dl(D.dt("Grid"),D.dd(source.grid),
                                D.dt("Channels"),D.dd(string(source.channels)),
                                D.dt("Method"),D.dd(g.step < 3 ? "Pending" : METHODS[g.method].name))),
        D.div(D.h2(title), D.p(tip); class="tip");
        var"aria-label"="Sample details and help")
end

function guide_html(g)
    tree = D.div(navigation(g), lesson(g), context_view(g); class="workspace")
    sprint(show, MIME"text/html"(), tree)
end
