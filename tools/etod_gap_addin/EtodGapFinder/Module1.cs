using ArcGIS.Desktop.Framework;
using ArcGIS.Desktop.Framework.Contracts;

namespace EtodGapFinder
{
    internal class Module1 : Module
    {
        private static Module1 _this;
        public static Module1 Current => _this ??= (Module1)FrameworkApplication.FindModule("EtodGapFinder_Module");
    }

    internal class ShowDockpaneButton : Button
    {
        protected override void OnClick()
        {
            var pane = FrameworkApplication.DockPaneManager.Find("EtodGapFinder_Dockpane");
            pane?.Activate();
        }
    }
}
