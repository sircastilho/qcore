"""Withdrawn desktop smoke test for the synthetic selector and render path."""
from pathlib import Path
from tempfile import TemporaryDirectory
import tkinter as tk
from qcore_review import Review


def run():
    folder = Path("figures/task_16")
    folder.mkdir(parents=True,exist_ok=True)
    root = tk.Tk()
    root.withdraw()
    app = Review(root)
    with TemporaryDirectory() as tmp:
        app.example()
        app.fields["output"].set(str(Path(tmp)/"demo"))
        app.start()
        def check():
            if str(app.button["state"])=="normal":
                root.quit()
            else:
                root.after(100,check)
        root.after(100,check)
        root.after(90000,root.quit)
        root.mainloop()
        try:
            assert app.pick.current()==0, app.status.get()
            for idx in (0,53):
                app.pick.current(idx)
                app.show()
                print(app.detail.get())
                for ext in ("pdf","svg"):
                    app.fig.savefig(folder/f"pose{idx+1}.{ext}")
        finally:
            app.pool.shutdown()
            root.destroy()


if __name__=="__main__":
    run()
