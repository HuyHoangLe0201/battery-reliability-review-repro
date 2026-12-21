"""Run all standalone reproduction scripts for RINENG-D-26-24430."""
import reproduce_figure6
import reproduce_figure12
import reproduce_figure13

if __name__ == "__main__":
    reproduce_figure6.compute_all()
    reproduce_figure12.compute_all()
    reproduce_figure13.compute_all()
    print("All reproducibility outputs generated cleanly in outputs/.")
