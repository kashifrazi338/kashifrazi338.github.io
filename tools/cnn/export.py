import torch, timm, os
os.makedirs("out", exist_ok=True)
for name in ["resnet18.a1_in1k", "mobilenetv3_large_100.ra_in1k", "convnext_atto.d2_in1k"]:
    m = timm.create_model(name, pretrained=True, num_classes=0).eval()
    cfg = m.pretrained_cfg
    x = torch.randn(1, 3, 128, 128)
    f = f"out/{name.split('.')[0]}.onnx"
    torch.onnx.export(m, x, f, input_names=["img"], output_names=["feat"], dynamic_axes={"img": {0: "n", 2: "h", 3: "w"}, "feat": {0: "n"}}, opset_version=17, dynamo=False)
    print(name, os.path.getsize(f) // 1e6, "MB", cfg.get("mean"), cfg.get("std"), m(x).shape)
