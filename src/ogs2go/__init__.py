"""OGs2GO tools and reproducible workflow execution."""
__version__ = "1.0.0"


def Enrich4NMS(**kwargs):
    """Public entry point; see ogs2go.enrich4nms.Enrich4NMS."""
    from .enrich4nms import Enrich4NMS as run
    return run(**kwargs)
