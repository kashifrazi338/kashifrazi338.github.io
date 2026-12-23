using System.Windows.Controls;

namespace EtodGapFinder
{
    public partial class EtodGapDockpaneView : UserControl
    {
        public EtodGapDockpaneView()
        {
            InitializeComponent();
        }

        private void LogBox_TextChanged(object sender, TextChangedEventArgs e) => LogBox.ScrollToEnd();
    }
}
