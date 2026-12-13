//! Qualify contact retirement through the actual published inspection host.
use super::*;

fn dragging(canvas: &Element) -> bool {
    canvas.get_attribute("class").is_some_and(|class| {
        class
            .split_ascii_whitespace()
            .any(|name| name == "dragging")
    })
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "The browser expresses pointer positions in integral CSS pixels."
)]
pub(super) async fn qualify(app: &Frame) -> Result<()> {
    app.presented_frames().await?;
    let canvas = app.element("canvas")?;
    let point = || {
        let rect = canvas.get_bounding_client_rect();
        [
            (rect.left() + rect.width() * 0.15).round() as i32,
            (rect.top() + rect.height() * 0.5).round() as i32,
        ]
    };
    let press = |point| {
        Frame::with_synthetic_capture(&canvas, || {
            Frame::viewport_pointer(&canvas, "pointerdown", point, 0, 1)
        })
    };
    for operation in ["view", "fit", "blur", "modal"] {
        let start = point();
        press(start)?;
        assert!(dragging(&canvas), "{operation}: scene contact begins");
        match operation {
            "view" => app.click_query("#viewTabs [data-view='0']")?,
            "fit" => app.click("fit")?,
            "blur" => {
                let win = app
                    .0
                    .content_window()
                    .ok_or_else(|| error("application window unavailable"))?;
                win.dispatch_event(&Event::new("blur")?)?;
            }
            _ => {
                app.click("graphicsSettings")?;
                assert_eq!(app.attribute("#graphicsSettings", "aria-pressed")?, "true");
                app.click("graphicsSettings")?;
            }
        }
        assert!(
            !dragging(&canvas),
            "{operation}: operation retires the held contact immediately"
        );
        app.presented_frames().await?;
        app.ready("contact retirement publication").await?;
        let camera = app.report().await?["viewport_camera"].clone();
        assert!(camera.is_object(), "report includes camera state");
        Frame::viewport_pointer(
            &canvas,
            "pointermove",
            [start[0] + 30, start[1] + 20],
            -1,
            1,
        )?;
        Frame::viewport_pointer(&canvas, "pointerup", [start[0] + 30, start[1] + 20], 0, 0)?;
        app.presented_frames().await?;
        assert!(
            !dragging(&canvas),
            "{operation}: stale contact cannot restart"
        );
        assert_eq!(
            app.report().await?["viewport_camera"],
            camera,
            "{operation}: retired contact cannot move the camera"
        );
        press(point())?;
        assert!(
            dragging(&canvas),
            "{operation}: a new press works after retirement"
        );
        Frame::viewport_pointer(&canvas, "pointercancel", point(), 0, 0)?;
        assert!(
            !dragging(&canvas),
            "explicit cancellation completes the new gesture"
        );
    }
    app.click_query("#viewTabs [data-view='-1']")?;
    app.click("fit")?;
    app.presented_frames().await?;
    app.ready("restored comparison").await?;
    app.assert_gpu()
}
